"""Run the 710b310 workflow without shell pipelines or shared stage markers."""

import json
import os
from pathlib import Path
import re
import shutil
import tempfile

from .correction import Correction
from .process import PipelineError, Runner, expect_files
from .results import validate_result_pair


LONG_READ_ARGS = {
    "ont": "-N 1000 -r 10 --no-long-join",
    "pb": "-N 1000 -r 10 --no-long-join -Hk19",
    "hifi": "-N 1000 -r 10 --no-long-join -k19 -w19 -U50,500 -g10k -A1 -B4 -O6,26 -E2,1 -s200",
}
RESULT_SUFFIXES = (".scaff_seqs", ".gap_fill_detail")


def input_file(value, option):
    if not value:
        raise PipelineError(f"{option} is required")
    path = Path(value).absolute()
    if not path.is_file():
        raise PipelineError(f"{option}: no such file: {path}")
    return path


def find_executable(value):
    candidate = shutil.which(str(value))
    if candidate is None and os.name == "nt" and not Path(value).suffix:
        candidate = shutil.which(str(value) + ".exe")
    return Path(candidate).absolute() if candidate is not None else None


def executable(value, option):
    if not value:
        raise PipelineError(f"{option} is required")
    candidate = find_executable(value)
    if candidate is None:
        raise PipelineError(f"{option}: executable not found: {value}")
    return candidate


def resolve_minimap2(override, bin_dir):
    if override is not None:
        return executable(override, "--minimap2")
    # The stage CLIs and their bundled mapper share a build/install root. If
    # the stage bin directory was overridden, don't probe an unrelated build.
    root = bin_dir.parent
    for bundled in (root / "minimap2" / "minimap2", root / "minimap2"):
        candidate = find_executable(bundled)
        if candidate is not None:
            return candidate
    return executable("minimap2", "--minimap2")


def suffixed(prefix, suffix):
    return prefix.with_name(prefix.name + suffix)


def check_output_paths(output, inputs):
    for suffix in RESULT_SUFFIXES:
        target = suffixed(output, suffix)
        for source in inputs:
            same_inode = target.is_file() and target.samefile(source)
            if target.resolve() == source.resolve() or same_inode:
                raise PipelineError(f"output would replace an input: {target}")


class Workflow:
    def __init__(self, args, runner, scaff, reads, tools, mode):
        self.args = args
        self.runner = runner
        self.prefix = runner.directory / "assembly"
        self.contigs = suffixed(self.prefix, ".contig")
        self.scaff_info = suffixed(self.prefix, ".orignial_scaff_infos")
        self.name_map = suffixed(self.prefix, ".name_map")
        self.updated_scaff_info = suffixed(self.prefix, ".updated_scaff_infos")
        self.scaff = scaff
        self.reads = reads
        self.tools = tools
        self.mode = mode
        self.mapping_args = (LONG_READ_ARGS[args.tgstype].split()
                             if args.minmap_arg is None else args.minmap_arg)
        self.min_match = args.min_match if args.min_match is not None else (300 if args.tgstype == "ont" else 200)
        self.min_idy = args.min_idy if args.min_idy is not None else (0.3 if args.tgstype == "ont" else 0.2)

    def map_paf(self, phase, reads, dest):
        mapping = [self.tools["minimap2"], *self.mapping_args, "-t", str(self.args.thread), self.contigs, reads]
        prepare = [self.tools["tgspaf"], "prepare"]
        if self.args.keep_raw_paf:
            raw = suffixed(self.prefix, f".{phase}.r2c.paf")
            self.runner.command(phase + ".minimap2", mapping, stdout=raw)
            self.runner.command(phase + ".tgspaf", prepare, stdin=raw, stdout=dest)
        else:
            self.runner.pipeline([(phase + ".minimap2", mapping), (phase + ".tgspaf", prepare)], stdout=dest)

    def execute(self):
        args = self.args
        progress = self.runner.record
        progress("01 Split scaffolds", announce=True)
        self.runner.command("01.seqsplit", [self.tools["tgsseqsplit"], "--input_scaff", self.scaff, "--prefix", self.prefix])
        expect_files(self.contigs, self.scaff_info, self.name_map)
        if not self.contigs.stat().st_size:
            raise PipelineError(f"01.seqsplit: no scaffold sequences in {self.scaff}")

        final_reads = self.reads
        if self.mode != "ne":
            progress("02 Select candidate reads", announce=True)
            prepared = suffixed(self.prefix, ".candidate.filter.paf")
            candidates = suffixed(self.prefix, ".candidates.fasta")
            self.map_paf("02.candidate", self.reads, prepared)
            self.runner.command("02.gapcandidate", [self.tools["tgsgapcandidate"], "--ont_reads_a", self.reads,
                                "--contig2ont_paf", prepared, "--min_nread", str(args.min_nread),
                                "--max_nread", str(args.max_nread), "--candidate_max", str(args.max_candidate),
                                "--candidate_shake_filter", "--candidate_merge"],
                                stdin=self.scaff_info, stdout=candidates)
            if not args.keep_filtered_paf:
                prepared.unlink()
            progress(f"03 Correct candidate reads with {self.mode}", announce=True)
            correction = Correction(args, self.runner, self.prefix, self.reads,
                                    self.tools, self.mode, self.mapping_args)
            final_reads = correction.run(candidates)

        progress("04 Map reads and fill gaps", announce=True)
        prepared = suffixed(self.prefix, ".fill.filter.paf")
        self.map_paf("04.fill", final_reads, prepared)
        fill = [self.tools["tgsgapcloser"], "--ont_reads_a", final_reads, "--contig2ont_paf", prepared,
                f"--min_match={self.min_match}", f"--min_idy={self.min_idy}", "--prefix", self.prefix]
        if args.g_check:
            fill.append("--use_gapsize_check")
        self.runner.command("04.gapcloser", fill)
        expect_files(self.updated_scaff_info)
        if not args.keep_filtered_paf:
            prepared.unlink()
        progress("05 Generate and validate final sequences", announce=True)
        self.runner.command("05.seqgen", [self.tools["tgsseqgen"], "--prefix", self.prefix])
        results = [suffixed(self.prefix, suffix) for suffix in RESULT_SUFFIXES]
        expect_files(*results)
        try:
            validate_result_pair(*results)
        except ValueError as error:
            raise PipelineError(f"05.result-validation: {error}") from error
        return results


def validate(args):
    scaff = input_file(args.scaff, "--scaff")
    reads = input_file(args.reads, "--reads")
    if not args.output or not Path(args.output).name or args.output.endswith(("/", "\\")):
        raise PipelineError("--output must be a nonempty file prefix")
    output = Path(args.output).absolute()
    mode = "ne" if args.ne else ("pilon" if args.ngs else "racon")
    project_dir = Path(__file__).resolve().parents[1]
    bin_dir = Path(os.environ.get("TGSGAPCLOSER_BIN_DIR") or project_dir / "tgsgapcloserbin").absolute()
    names = ["tgsseqsplit", "tgspaf", "tgsgapcloser", "tgsseqgen"]
    if mode != "ne":
        names.append("tgsgapcandidate")
    tools = {name: executable(bin_dir / name, name) for name in names}
    tools["minimap2"] = resolve_minimap2(args.minimap2, bin_dir)
    if mode == "racon":
        tools["racon"] = executable(args.racon, "--racon (or specify --ne or --ngs)")
    elif mode == "pilon":
        tools["ngs"] = input_file(args.ngs, "--ngs")
        tools["pilon"] = input_file(args.pilon, "--pilon")
        tools["java"] = executable(args.java, "--java")
        tools["samtools"] = executable(args.samtools, "--samtools")
        if not re.fullmatch(r"[1-9]\d*[mMgG]", args.pilon_mem):
            raise PipelineError("--pilon_mem must be a positive amount followed by M or G")
    inputs = [scaff, reads]
    if mode == "pilon":
        inputs.extend((tools["ngs"], tools["pilon"]))
    check_output_paths(output, inputs)
    return scaff, reads, output, mode, tools


def publish(results, output, directory):
    """Replace existing results only after all stages succeed; roll back a handled partial publish."""
    targets = [suffixed(output, suffix) for suffix in RESULT_SUFFIXES]
    backups = {}
    for target in targets:
        if target.is_symlink() or (target.exists() and not target.is_file()):
            raise PipelineError(f"refusing to replace non-regular output: {target}")
        if target.exists():
            backup = directory / (target.name + ".previous")
            try:
                os.link(target, backup)
            except OSError:
                shutil.copyfile(target, backup)
            backups[target] = backup
    replaced = []
    try:
        for source, target in zip(results, targets):
            os.replace(source, target)
            replaced.append(target)
    except (OSError, KeyboardInterrupt):
        for target in reversed(replaced):
            if target in backups:
                os.replace(backups[target], target)
            else:
                target.unlink()
        raise
    for backup in backups.values():
        backup.unlink()
    return targets


def run(args):
    scaff, reads, output, mode, tools = validate(args)
    root = suffixed(output, ".work")
    root.mkdir(parents=True, exist_ok=True)
    directory = Path(tempfile.mkdtemp(prefix="run-", dir=root))
    runner = Runner(directory)
    runner.record(f"Run directory: {directory}", announce=True)
    workflow = Workflow(args, runner, scaff, reads, tools, mode)
    try:
        runner.record(f"MODE {mode} THREADS {args.thread} LONG_READ_ARGS {json.dumps(workflow.mapping_args)}")
        results = workflow.execute()
        # Distinct runs may execute in parallel, but must not publish the same prefix simultaneously.
        lock = root / "publish.lock"
        try:
            handle = lock.open("x")
        except FileExistsError as error:
            raise PipelineError(f"another run is publishing this prefix, or left a stale lock: {lock}") from error
        try:
            with handle:
                targets = publish(results, output, directory)
        finally:
            lock.unlink()
    except (PipelineError, OSError, KeyboardInterrupt) as error:
        runner.record(f"FAILED {error or type(error).__name__}")
        if isinstance(error, KeyboardInterrupt):
            raise
        raise PipelineError(f"{error} (run log: {runner.journal})") from error
    runner.record("COMPLETE " + " ".join(str(target) for target in targets), announce=True)
