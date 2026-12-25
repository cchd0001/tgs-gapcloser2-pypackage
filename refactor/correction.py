"""Split, correct and merge candidate reads with round and resource limits."""

from collections import OrderedDict
from concurrent.futures import FIRST_COMPLETED, ThreadPoolExecutor, wait
from dataclasses import dataclass
import os
import shutil

from .process import PipelineError


@dataclass(frozen=True)
class CorrectionBudget:
    workers: int
    threads: int
    heap: str = ""
    sort_mem: str = ""

    @classmethod
    def for_run(cls, args, mode, active_chunks):
        workers = min(args.jobs, args.thread, max(1, active_chunks))
        if mode != "pilon":
            return cls(workers, args.thread // workers)

        # samtools sort needs at least 1 MiB per thread. This caps configured
        # aggregate sort memory and Java heap, not the programs' total RSS.
        budget_mib = memory_mib(args.pilon_mem)
        workers = min(workers, budget_mib)
        heap_mib = budget_mib // workers
        threads = min(args.thread // workers, heap_mib)
        heap = args.pilon_mem if workers == 1 else f"{heap_mib}M"
        per_thread = heap_mib // threads
        if per_thread >= 1024 and heap[-1].lower() == "g":
            sort_mem = f"{per_thread // 1024}G"
        else:
            sort_mem = f"{per_thread}M"
        return cls(workers, threads, heap, sort_mem)


class Correction:
    def __init__(self, args, runner, prefix, reads, tools, mode, mapping_args):
        self.args = args
        self.runner = runner
        self.prefix = prefix
        self.reads = reads
        self.tools = tools
        self.mode = mode
        self.mapping_args = mapping_args

    def run(self, candidates):
        rounds = self.args.r_round if self.mode == "racon" else self.args.p_round
        chunks = split_candidates(candidates, self.args.chunk, self.runner.directory)
        active_chunks = sum(chunk is not None for chunk in chunks)
        budget = CorrectionBudget.for_run(self.args, self.mode, active_chunks)
        self.runner.record(f"CORRECTION_WORKERS {budget.workers} TOOL_THREADS_PER_WORKER {budget.threads}")
        if self.mode == "pilon":
            self.runner.record(f"CORRECTION_PILON_HEAP_PER_WORKER {budget.heap} "
                               f"SORT_MEMORY_PER_THREAD {budget.sort_mem}")
        if not active_chunks:
            self.runner.record(f"03.{self.mode}: no candidate reads to correct")
            rounds = 0

        # Keep logs for all chunks attempted in the last executed round, even
        # when Racon legitimately produces no polished sequences for some.
        stage_logs = []
        log_suffix = "pilon.stdout.log" if self.mode == "pilon" else "racon.log"
        for round_id in range(rounds):
            self.runner.record(f"Correction round {round_id + 1}/{rounds}", announce=True)
            stage_logs = [self.runner.logs / f"03.{round_id}.{index}.{log_suffix}"
                          for index, source in enumerate(chunks) if source is not None]
            chunks = self._run_round(round_id, chunks, budget)
            if not any(chunk is not None for chunk in chunks):
                break

        merged = self.prefix.with_name(f"{self.prefix.name}.ont.{self.mode}.fasta")
        merge_files(chunks, merged, separate_records=True)
        log = self.runner.logs / f"03.{self.mode}.merged.log"
        merge_files(stage_logs, log)
        return merged

    def _run_round(self, round_id, chunks, budget):
        # A slot is either a usable FASTA or None (no sequences to carry forward).
        destinations = [None] * len(chunks)
        pending = ((index, source) for index, source in enumerate(chunks) if source is not None)
        if budget.workers == 1:
            for index, source in pending:
                destinations[index] = self._correct_chunk(round_id, index, source, budget)
        else:
            self._run_parallel(round_id, pending, destinations, budget)
        return destinations

    def _run_parallel(self, round_id, pending, destinations, budget):
        # Keep only one future per worker in flight. A result always goes into
        # its original chunk slot; completion order must not affect the merge.
        with ThreadPoolExecutor(max_workers=budget.workers) as executor:
            running = {}
            try:
                while True:
                    while len(running) < budget.workers:
                        task = next(pending, None)
                        if task is None:
                            break
                        index, source = task
                        future = executor.submit(self._correct_chunk, round_id, index, source, budget)
                        running[future] = index
                    if not running:
                        break
                    finished, _ = wait(running, return_when=FIRST_COMPLETED)
                    for future in finished:
                        destinations[running.pop(future)] = future.result()
            except BaseException:
                self.runner.cancel()
                for future in running:
                    future.cancel()
                raise

    def _correct_chunk(self, round_id, index, source, budget):
        tag = f"{round_id}.{index}"
        stage = f"03.{tag}"
        directory = self.runner.directory / "correction" / tag
        directory.mkdir(parents=True)
        if self.mode == "racon":
            return self._racon_chunk(stage, directory, source, budget.threads)
        return self._pilon_chunk(stage, directory, source, budget)

    def _racon_chunk(self, stage, directory, source, threads):
        dest = directory / "racon.fasta"
        alignment = directory / "overlaps.paf"
        self.runner.command(stage + ".minimap2", [self.tools["minimap2"], *self.mapping_args,
                            "-t", str(threads), source, self.reads], stdout=alignment)
        label = stage + ".racon"
        self.runner.command(label, [self.tools["racon"], "-t", str(threads), self.reads,
                            alignment, source], stdout=dest)
        log = self.runner.logs / f"{label}.log"
        if corrected_fasta_is_empty(label, source, dest, log):
            # A nonempty PAF does not imply usable coverage: Racon can finish
            # consensus but omit every target when none could be polished.
            if alignment.stat().st_size == 0:
                reason = "minimap2 produced no overlap records"
            elif racon_finished_consensus(log):
                reason = "Racon finished consensus; unpolished targets are omitted by default"
            else:
                raise PipelineError(f"{label}: empty corrected FASTA {dest} for nonempty input {source}; "
                                    f"overlaps: {alignment}; log: {log}")
            self.runner.record(f"{label}: no polished sequences ({reason}); input: {source}; "
                               f"logs: {log}, {self.runner.logs / (stage + '.minimap2.log')}",
                               announce=True)
            dest = None
        if not self.args.keep_raw_paf:
            alignment.unlink()
        return dest

    def _pilon_chunk(self, stage, directory, source, budget):
        tools = self.tools
        index = directory / "reference.mmi"
        sam = directory / "alignments.sam"
        filtered = directory / "alignments.filtered.sam"
        bam = directory / "alignments.bam"
        sorted_bam = directory / "alignments.sorted.bam"
        threads = budget.threads
        thread_flag = ["-@", str(threads - 1)]  # samtools -@ counts additional threads.

        self.runner.command(stage + ".index-reference", [tools["minimap2"], "-t", str(threads), "-d", index, source])
        self.runner.command(stage + ".map-ngs", [tools["minimap2"], "-t", str(threads), "-k14", "-w5",
                            "-n2", "-m20", "-s", "40", "--sr", "--frag", "yes",
                            f"--split-prefix={directory / 'mapping'}", "-a", index, tools["ngs"]], stdout=sam)
        filter_sam_header(sam, filtered)
        sam.unlink()
        self.runner.command(stage + ".samtools-view", [tools["samtools"], "view", "-bo", bam, filtered, *thread_flag])
        filtered.unlink()
        self.runner.command(stage + ".samtools-sort", [tools["samtools"], "sort", "-m", budget.sort_mem,
                            bam, "-o", sorted_bam, *thread_flag])
        bam.unlink()
        self.runner.command(stage + ".samtools-index", [tools["samtools"], "index", sorted_bam, *thread_flag])
        label = stage + ".pilon"
        stdout_log = self.runner.logs / f"{label}.stdout.log"
        self.runner.command(label, [tools["java"], f"-Xmx{budget.heap}", "-jar", tools["pilon"],
                            "--fix", "all", "--genome", source, "--bam", sorted_bam, "--output", "pilon",
                            "--outdir", directory, "--diploid", "--threads", str(threads)],
                            stdout=stdout_log)
        dest = directory / "pilon.fasta"
        logs = f"{stdout_log}, {self.runner.logs / (label + '.log')}"
        if corrected_fasta_is_empty(label, source, dest, logs):
            raise PipelineError(f"{label}: empty corrected FASTA {dest} for nonempty input {source}; logs: {logs}")
        sorted_bam.unlink()
        for bai in (sorted_bam.with_suffix(".bam.bai"), sorted_bam.with_suffix(".bai")):
            if bai.is_file():
                bai.unlink()
        index.unlink()
        return dest


def corrected_fasta_is_empty(label, source, dest, logs):
    if not dest.is_file():
        raise PipelineError(f"{label}: missing corrected FASTA {dest} for nonempty input {source}; logs: {logs}")
    # A product with only a header or tool messages is not an empty FASTA.
    # Probe the first record without rescanning the whole file before merging.
    with dest.open("rb") as stream:
        header = stream.readline()
        if not header:
            return True
        if header.startswith(b">") and header[1:].strip():
            for line in stream:
                if line.startswith(b">"):
                    break
                if line.strip():
                    return False
    raise PipelineError(f"{label}: corrected FASTA {dest} has no usable first record; "
                        f"input: {source}; logs: {logs}")


def racon_finished_consensus(log):
    # Upstream Racon logs the small-run completion directly, or the final
    # progress bar after all windows. Require positive evidence, not just exit 0.
    with log.open("r", encoding="utf-8", errors="replace") as stream:
        return any(line.startswith(("[racon::Polisher::polish] generated consensus ",
                                    "[racon::Polisher::polish] generating consensus [====================] "))
                   for line in stream)


def split_candidates(candidates, count, directory):
    if count == 1:
        return [candidates if candidates.stat().st_size else None]
    paths = [None] * count
    handles = OrderedDict()
    current = 0
    record = 0
    # Same round-robin as the old AWK: the first record goes to chunk 1, not 0.
    try:
        with candidates.open("rb") as source:
            for line in source:
                if line.startswith(b">"):
                    record += 1
                    current = record % count
                handle = handles.pop(current, None)
                if handle is None:
                    if len(handles) >= 32:
                        handles.popitem(last=False)[1].close()
                    if paths[current] is None:
                        paths[current] = directory / f"chunk-{current}.fasta"
                    handle = paths[current].open("ab")
                handles[current] = handle
                handle.write(line)
    finally:
        for handle in handles.values():
            handle.close()
    return paths


def merge_files(paths, destination, *, separate_records=False):
    with destination.open("wb") as target:
        needs_newline = False
        for path in paths:
            if path is None:
                continue
            if path.stat().st_size == 0:
                if separate_records:
                    raise PipelineError(f"correction merge: corrected FASTA became empty: {path}")
                continue
            with path.open("rb") as source:
                if needs_newline:
                    target.write(b"\n")
                if separate_records:
                    source.seek(-1, os.SEEK_END)
                    needs_newline = source.read(1) != b"\n"
                    source.seek(0)
                shutil.copyfileobj(source, target, length=1024 * 1024)


def memory_mib(value):
    return int(value[:-1]) * (1024 if value[-1].lower() == "g" else 1)


def filter_sam_header(source, destination):
    """Match the old @SQ deduplication without iterating through SAM alignments."""
    seen = {b"none"}
    with source.open("rb") as src, destination.open("wb") as dst:
        for line in src:
            if not line.startswith(b"@"):
                dst.write(line)
                shutil.copyfileobj(src, dst, length=1024 * 1024)
                return
            fields = line.split(maxsplit=2)
            if fields[0] == b"@SQ":
                name = fields[1] if len(fields) > 1 else b""
                if name in seen:
                    continue
                seen.add(name)
            dst.write(line)
