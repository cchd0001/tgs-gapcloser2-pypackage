"""Compatibility CLI for the installed package, backed by the public API."""

from . import CandidateOptions, CorrectionOptions, FillOptions, MappingOptions, PipelineOptions, run
from ._workflow.__main__ import main as _legacy_cli


def _execute(args):
    mode = "none" if args.ne else ("pilon" if args.ngs else "racon")
    options = PipelineOptions(
        mapping=MappingOptions(read_type=args.tgstype, threads=args.thread, arguments=args.minmap_arg,
                               minimap2=args.minimap2, keep_raw_paf=args.keep_raw_paf),
        candidates=CandidateOptions(min_reads=args.min_nread, max_reads=args.max_nread,
                                    max_candidates=args.max_candidate),
        correction=CorrectionOptions(mode=mode, chunks=args.chunk, jobs=args.jobs,
                                     rounds=args.p_round if mode == "pilon" else args.r_round,
                                     racon=args.racon, ngs=args.ngs, pilon=args.pilon,
                                     java=args.java, samtools=args.samtools, pilon_memory=args.pilon_mem),
        fill=FillOptions(min_match=args.min_match, min_identity=args.min_idy, gap_size_check=args.g_check),
        keep_alignments=args.keep_filtered_paf,
    )
    return run(args.scaff, args.reads, args.output, options=options, announce=True)


def main(argv=None):
    return _legacy_cli(argv, execute=_execute, prog="tgsgapcloser2")
