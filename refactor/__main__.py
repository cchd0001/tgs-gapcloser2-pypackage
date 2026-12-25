"""Run the gap closer with ``python -m refactor`` from the project root."""

import argparse
import math
import shlex
import sys

from .pipeline import PipelineError, run


def positive_int(value):
    number = int(value)
    if number < 1:
        raise argparse.ArgumentTypeError("must be at least 1")
    return number


def finite_float(value):
    number = float(value)
    if not math.isfinite(number):
        raise argparse.ArgumentTypeError("must be a finite number")
    return number


def parser(prog="python -m refactor"):
    cli = argparse.ArgumentParser(
        prog=prog, allow_abbrev=False,
        description="Fill scaffold gaps with TGS reads using the native gap-closing tools.",
    )
    cli.add_argument("--scaff", required=True, help="input scaffold FASTA")
    cli.add_argument("--reads", required=True, help="input long-read FASTA")
    cli.add_argument("--output", required=True, help="output prefix; .scaff_seqs and .gap_fill_detail")
    cli.add_argument("--ne", action="store_true", help="skip error correction")
    cli.add_argument("--racon", help="Racon executable (path or PATH name)")
    cli.add_argument("--ngs", help="short reads; selects Pilon correction unless --ne is given")
    cli.add_argument("--pilon", help="Pilon JAR (required with --ngs)")
    cli.add_argument("--samtools", help="samtools executable (required with --ngs)")
    cli.add_argument("--java", help="Java executable (required with --ngs)")
    cli.add_argument("--minimap2", help="minimap2 path or PATH name (default: bundled build, then PATH)")
    cli.add_argument("--minmap_arg", help="replacement long-read minimap2 arguments, e.g. '-x asm20'")
    cli.add_argument("--tgstype", choices=("ont", "pb", "hifi"), default="ont")
    cli.add_argument("--min_idy", type=finite_float, help="gap-fill identity cutoff; 0.3 ONT, 0.2 PB/HiFi")
    cli.add_argument("--min_match", type=int, help="gap-fill match cutoff; 300 ONT, 200 PB/HiFi")
    cli.add_argument("--thread", type=positive_int, default=16, help="tool worker-thread budget (default: 16)")
    cli.add_argument("--chunk", type=positive_int, default=3, help="candidate correction chunks (default: 3)")
    cli.add_argument("--jobs", "--chunk-jobs", type=positive_int, default=1,
                     help="maximum concurrent correction chunks, capped by --thread (default: 1)")
    cli.add_argument("--pilon_mem", default="300G", help="Pilon Java heap budget, e.g. 300G or 4096M (default: 300G)")
    cli.add_argument("--p_round", type=positive_int, default=3, help="Pilon correction rounds (default: 3)")
    cli.add_argument("--r_round", type=positive_int, default=1, help="Racon correction rounds (default: 1)")
    cli.add_argument("--g_check", action="store_true", help="enable gap-size difference checks")
    cli.add_argument("--min_nread", type=positive_int, default=1, help="candidate minimum bridging reads (default: 1)")
    cli.add_argument("--max_nread", type=int, default=-1, help="candidate maximum bridging reads (default: -1)")
    cli.add_argument("--max_candidate", type=int, default=200, help="candidate alignment cap (default: 200)")
    cli.add_argument("--keep-raw-paf", action="store_true", help="save raw minimap2 PAFs in the run directory")
    cli.add_argument("--keep-filtered-paf", action="store_true", help="keep the C++ core's filtered PAF inputs for inspection")
    return cli


def main(argv=None, *, execute=run, prog="python -m refactor"):
    argv = list(sys.argv[1:] if argv is None else argv)
    cli = parser(prog)
    if not argv:
        cli.print_help()
        return 0

    # argparse needs the equals form for a separate value such as '-c'.
    for index in range(len(argv) - 1, 0, -1):
        if argv[index - 1] == "--minmap_arg":
            argv[index - 1:index + 1] = ["--minmap_arg=" + argv[index]]
    args = cli.parse_args(argv)
    if args.minmap_arg is not None:
        try:
            args.minmap_arg = shlex.split(args.minmap_arg)
        except ValueError as error:
            cli.error(f"invalid --minmap_arg: {error}")

    try:
        execute(args)
    except (PipelineError, OSError, ValueError) as error:
        print(f"ERROR: {error}", file=sys.stderr)
        return 1
    except KeyboardInterrupt:
        print("Interrupted", file=sys.stderr)
        return 130
    return 0


if __name__ == "__main__":
    sys.exit(main())
