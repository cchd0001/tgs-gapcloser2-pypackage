"""File-backed stage API. Every invocation writes to an independent run directory."""

from contextlib import contextmanager
from dataclasses import dataclass
import json
from pathlib import Path
import tempfile
from types import SimpleNamespace

from . import _native
from ._config import CandidateOptions, CorrectionOptions, FillOptions, MappingOptions, PipelineOptions, ReadType
from ._workflow.correction import Correction
from ._workflow.pipeline import (RESULT_SUFFIXES, check_output_paths, executable, find_executable,
                                 input_file, publish, suffixed)
from ._workflow.process import PipelineError, Runner, expect_files
from ._workflow.results import validate_result_pair


@dataclass(frozen=True, slots=True)
class AssemblyArtifacts:
    prefix: Path

    @property
    def contigs(self) -> Path:
        return suffixed(self.prefix, ".contig")

    @property
    def original_layout(self) -> Path:
        return suffixed(self.prefix, ".orignial_scaff_infos")

    @property
    def name_map(self) -> Path:
        return suffixed(self.prefix, ".name_map")

    def files(self) -> tuple[Path, Path, Path]:
        return self.contigs, self.original_layout, self.name_map


@dataclass(frozen=True, slots=True)
class PreparedAlignment:
    assembly: AssemblyArtifacts
    reads: Path
    prepared_paf: Path
    read_type: ReadType = "ont"
    raw_paf: Path | None = None


@dataclass(frozen=True, slots=True)
class FilledAssembly:
    assembly: AssemblyArtifacts
    updated_layout: Path


@dataclass(frozen=True, slots=True)
class RunResult:
    fasta: Path
    gap_detail: Path
    filled: FilledAssembly
    work_dir: Path
    log: Path
    final_alignment: PreparedAlignment | None = None
    candidate_alignment: PreparedAlignment | None = None
    candidates: Path | None = None


@contextmanager
def _session(work_dir, announce=False):
    root = Path(work_dir).absolute()
    root.mkdir(parents=True, exist_ok=True)
    runner = Runner(Path(tempfile.mkdtemp(prefix="run-", dir=root)), announce=announce)
    runner.record(f"Run directory: {runner.directory}", announce=True)
    try:
        yield runner
    except (OSError, PipelineError, KeyboardInterrupt) as error:
        runner.record(f"FAILED {error or type(error).__name__}")
        if isinstance(error, KeyboardInterrupt):
            raise
        raise PipelineError(f"{error} (run log: {runner.journal})") from error


def _mapper(options):
    if options.minimap2 is not None:
        return executable(options.minimap2, "minimap2")
    return find_executable(_native.BIN_DIR / "minimap2.exe") or executable("minimap2", "minimap2")


def _assembly(assembly):
    result = AssemblyArtifacts(Path(assembly.prefix).absolute())
    expect_files(*result.files())
    return result


def _split(scaffolds, runner):
    runner.record("01 Split scaffolds", announce=True)
    assembly = AssemblyArtifacts(runner.directory / "assembly")
    _native.call("split", scaffolds, assembly.prefix)
    expect_files(*assembly.files())
    if not assembly.contigs.stat().st_size:
        raise PipelineError(f"01.seqsplit: no scaffold sequences in {scaffolds}")
    return assembly


def split_scaffolds(scaffolds, work_dir) -> AssemblyArtifacts:
    """Split input FASTA into contigs, original scaffold layout, and name map."""
    scaffolds = input_file(scaffolds, "scaffolds")
    with _session(work_dir) as runner:
        return _split(scaffolds, runner)


def _align(assembly, reads, options, mapper, phase, runner):
    destination = runner.directory / f"{phase}.filter.paf"
    raw = runner.directory / f"{phase}.r2c.paf" if options.keep_raw_paf else None
    # TGS-GapCloser2 direction: reference=contigs, query=long reads.
    argv = [mapper, *options.argv(), "-t", str(options.threads), assembly.contigs, reads]
    if raw is not None:
        runner.command(phase + ".minimap2", argv, stdout=raw)
        _native.call("prepare_paf", raw, destination)
    else:
        runner.consume_stdout(phase + ".minimap2", argv, lambda stream: _native.prepare_stream(stream, destination))
    return PreparedAlignment(assembly, reads, destination, options.read_type, raw)


def align_reads(assembly: AssemblyArtifacts, reads, work_dir, *, options: MappingOptions | None = None) -> PreparedAlignment:
    """Map reads as query to contigs as reference and return the prepared PAF."""
    options = options if options is not None else MappingOptions()
    assembly, reads = _assembly(assembly), input_file(reads, "reads")
    with _session(work_dir) as runner:
        return _align(assembly, reads, options, _mapper(options), "alignment", runner)


def prepare_alignment(assembly: AssemblyArtifacts, reads, raw_paf, work_dir, *, read_type: ReadType = "ont") -> PreparedAlignment:
    """Import a raw read-query/contig-target PAF made with these contig and read files."""
    MappingOptions(read_type=read_type)
    assembly = _assembly(assembly)
    reads, raw = input_file(reads, "reads"), input_file(raw_paf, "raw_paf")
    with _session(work_dir) as runner:
        prepared = runner.directory / "alignment.filter.paf"
        runner.record(f"Prepare PAF {raw}")
        _native.call("prepare_paf", raw, prepared)
        return PreparedAlignment(assembly, reads, prepared, read_type, raw)


def _checked_alignment(alignment):
    MappingOptions(read_type=alignment.read_type)
    return PreparedAlignment(_assembly(alignment.assembly), input_file(alignment.reads, "reads"),
                             input_file(alignment.prepared_paf, "prepared_paf"), alignment.read_type,
                             alignment.raw_paf)


def _select(alignment, options, runner):
    runner.record("02 Select candidate reads", announce=True)
    dest = runner.directory / "candidates.fasta"
    _native.call("select", alignment.reads, alignment.prepared_paf, alignment.assembly.original_layout, dest,
                 options.min_reads, options.max_reads, options.max_candidates, runner.logs / "02.gapcandidate.log")
    expect_files(dest)
    return dest


def select_candidates(alignment: PreparedAlignment, work_dir, *, options: CandidateOptions | None = None) -> Path:
    """Select candidate read segments from an alignment against the original long reads."""
    alignment = _checked_alignment(alignment)
    with _session(work_dir) as runner:
        return _select(alignment, options if options is not None else CandidateOptions(), runner)


def _correction_tools(options, mapper):
    tools = {"minimap2": mapper}
    if options.mode == "racon":
        tools["racon"] = executable(options.racon, "racon")
    elif options.mode == "pilon":
        tools.update(ngs=input_file(options.ngs, "ngs"), pilon=input_file(options.pilon, "pilon"),
                     java=executable(options.java, "java"), samtools=executable(options.samtools, "samtools"))
    return tools


def _correct(candidates, reads, options, mapping, tools, runner):
    if options.mode == "none":
        return reads
    runner.record(f"03 Correct candidate reads with {options.mode}", announce=True)
    args = SimpleNamespace(jobs=options.jobs, thread=mapping.threads, chunk=options.chunks,
                           pilon_mem=options.pilon_memory, p_round=options.rounds or 3,
                           r_round=options.rounds or 1, keep_raw_paf=mapping.keep_raw_paf)
    return Correction(args, runner, runner.directory / "assembly", reads,
                      tools, options.mode, mapping.argv()).run(candidates)


def correct_candidates(candidates, reads, work_dir, *, options: CorrectionOptions,
                       mapping: MappingOptions | None = None) -> Path:
    """Correct candidate segments via Racon/Pilon, or return original reads in mode 'none'."""
    reads = input_file(reads, "reads")
    if options.mode == "none":
        return reads
    candidates = input_file(candidates, "candidates")
    mapping = mapping if mapping is not None else MappingOptions()
    with _session(work_dir) as runner:
        return _correct(candidates, reads, options, mapping, _correction_tools(options, _mapper(mapping)), runner)


def _fill(alignment, options, runner):
    runner.record("04 Fill gaps", announce=True)
    minimum, identity = options.thresholds(alignment.read_type)
    updated = runner.directory / "assembly.updated_scaff_infos"
    _native.call("fill", alignment.reads, alignment.prepared_paf, alignment.assembly.prefix, updated,
                 minimum, identity, options.gap_size_check, runner.logs / "04.gapcloser.log")
    expect_files(updated)
    return FilledAssembly(alignment.assembly, updated)


def fill_gaps(alignment: PreparedAlignment, work_dir, *, options: FillOptions | None = None) -> FilledAssembly:
    """Fill gaps using a prepared PAF; does not rerun mapping or mutate input artifacts."""
    alignment = _checked_alignment(alignment)
    with _session(work_dir) as runner:
        return _fill(alignment, options if options is not None else FillOptions(), runner)


def _output_path(output):
    if not output or not Path(output).name or str(output).endswith(("/", "\\")):
        raise PipelineError("output must be a nonempty file prefix")
    return Path(output).absolute()


def _generate(filled, output, runner, inputs):
    runner.record("05 Generate and validate final sequences", announce=True)
    prefix = runner.directory / "result"
    _native.call("generate", filled.assembly.prefix, filled.updated_layout, prefix, runner.logs / "05.seqgen.log")
    results = [suffixed(prefix, suffix) for suffix in RESULT_SUFFIXES]
    expect_files(*results)
    try:
        validate_result_pair(*results)
    except ValueError as error:
        raise PipelineError(f"05.result-validation: {error}") from error
    if output is None:
        return results
    check_output_paths(output, inputs)
    lock = suffixed(output, ".work") / "publish.lock"
    try:
        handle = lock.open("x")
    except FileExistsError as error:
        raise PipelineError(f"another run is publishing this prefix, or left a stale lock: {lock}") from error
    try:
        with handle:
            return publish(results, output, runner.directory)
    finally:
        lock.unlink()


def _finish(filled, runner, output=None, inputs=(), final=None, candidate=None, candidates=None):
    targets = _generate(filled, output, runner, (*inputs, *filled.assembly.files(), filled.updated_layout))
    runner.record("COMPLETE " + " ".join(str(path) for path in targets), announce=True)
    return RunResult(*targets, filled, runner.directory, runner.journal, final, candidate, candidates)


def generate_scaffolds(filled: FilledAssembly, work_dir) -> RunResult:
    """Generate validated FASTA and gap detail from a filled scaffold layout."""
    filled = FilledAssembly(_assembly(filled.assembly), input_file(filled.updated_layout, "updated_layout"))
    with _session(work_dir) as runner:
        return _finish(filled, runner)


def rerun_fill(alignment: PreparedAlignment, output, *, options: FillOptions | None = None, announce=False) -> RunResult:
    """Change the final gap-fill parameters and publish new results without remapping."""
    alignment = _checked_alignment(alignment)
    output = _output_path(output)
    inputs = (alignment.reads, alignment.prepared_paf)
    if alignment.raw_paf is not None and Path(alignment.raw_paf).is_file():
        inputs += (Path(alignment.raw_paf),)
    with _session(suffixed(output, ".work"), announce) as runner:
        filled = _fill(alignment, options if options is not None else FillOptions(), runner)
        return _finish(filled, runner, output, inputs, final=alignment)


def run(scaffolds, reads, output, *, options: PipelineOptions | None = None, announce=False) -> RunResult:
    """Run and publish the complete workflow; retain reusable prepared PAFs by default."""
    options = options if options is not None else PipelineOptions()
    scaffolds = input_file(scaffolds, "scaffolds")
    reads = input_file(reads, "reads")
    output = _output_path(output)
    with _session(suffixed(output, ".work"), announce) as runner:
        mapper = _mapper(options.mapping)
        mode = options.correction.mode
        tools = _correction_tools(options.correction, mapper)
        inputs = [scaffolds, reads]
        if mode == "pilon":
            inputs.extend((tools["ngs"], tools["pilon"]))
        check_output_paths(output, inputs)
        runner.record(f"MODE {mode} THREADS {options.mapping.threads} "
                      f"LONG_READ_ARGS {json.dumps(options.mapping.argv())}")
        assembly = _split(scaffolds, runner)
        candidate = candidates = None
        final_reads = reads
        if mode != "none":
            candidate = _align(assembly, reads, options.mapping, mapper, "02.candidate", runner)
            candidates = _select(candidate, options.candidates, runner)
            if not options.keep_alignments:
                candidate.prepared_paf.unlink()
                candidate = None
            final_reads = _correct(candidates, reads, options.correction, options.mapping, tools, runner)
        final = _align(assembly, final_reads, options.mapping, mapper, "04.fill", runner)
        filled = _fill(final, options.fill, runner)
        if not options.keep_alignments:
            final.prepared_paf.unlink()
            final = None
        return _finish(filled, runner, output, inputs, final, candidate, candidates)
