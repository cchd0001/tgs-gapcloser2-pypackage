#!/usr/bin/env python3
"""Compare two TGS-GapCloser2 output prefixes.

Future regression on a POSIX system, from the refactor repository root, with
both versions built and the same minimap2 on PATH:

    refactor=$PWD
    original=$(realpath ../TGS-GapCloser2)
    jobs=$(mktemp -d)
    mkdir "$jobs/original" "$jobs/refactor"
    for build in original refactor; do
        if [ "$build" = original ]; then code=$original; else code=$refactor; fi
        (cd "$jobs/$build" && bash "$code/tgsgapcloser2" \
            --scaff "$original/example/input.scaff.fasta" \
            --reads "$original/example/ont.reads.fasta" \
            --output example --ne --thread 1) || exit 1
    done
    python3 "$refactor/test/compare_refactor_outputs.py" \
        "$jobs/original/example" "$jobs/refactor/example"

The fresh working directories keep the pipelines' done_step* markers separate.
The --ne example exercises fill PAF preparation; for candidate PAF preparation
as well, replace --ne in both runs with --racon /absolute/path/to/same/racon.
Exit status: 0 equivalent, 1 different, 2 missing or invalid output.
"""

import argparse
import sys
from pathlib import Path


def read_records(path, *, details=False):
    records = {}
    scaffold = None
    with path.open(encoding="utf-8") as handle:
        for number, line in enumerate(handle, 1):
            line = line.strip()
            if not line:
                continue
            if line.startswith(">"):
                header = line[1:].split(maxsplit=1)
                if not header:
                    raise ValueError(f"{path}:{number}: missing scaffold ID")
                scaffold = header[0]
                if scaffold in records:
                    raise ValueError(f"{path}:{number}: duplicate scaffold ID {scaffold!r}")
                records[scaffold] = []
            elif scaffold is None:
                raise ValueError(f"{path}:{number}: data before first scaffold header")
            elif details:
                fields = tuple(line.split())
                kind = fields[2] if len(fields) >= 3 else None
                count = {"S": 5, "N": 3, "F": 3}.get(kind)
                if len(fields) != count or not all(
                    field.isascii() and field.isdecimal()
                    for field in fields[:2] + fields[3:]
                ):
                    raise ValueError(f"{path}:{number}: invalid gap_fill_detail row")
                records[scaffold].append(fields)
            else:
                records[scaffold].append(line)
    if not records:
        raise ValueError(f"{path}: no scaffold records")
    if details:
        return records
    return {scaffold: "".join(lines) for scaffold, lines in records.items()}


def read_outputs(prefix):
    sequences = read_records(Path(f"{prefix}.scaff_seqs"))
    details = read_records(Path(f"{prefix}.gap_fill_detail"), details=True)
    if sequences.keys() != details.keys():
        missing = sorted(sequences.keys() - details.keys())
        extra = sorted(details.keys() - sequences.keys())
        raise ValueError(
            f"{prefix}: .gap_fill_detail scaffold IDs do not match .scaff_seqs "
            f"(missing: {missing}, extra: {extra})"
        )
    return sequences, details


def compare(original, refactor, label, *, details=False):
    for scaffold in sorted(original.keys() - refactor.keys()):
        yield f"{label}: missing scaffold ID {scaffold!r} in refactor"
    for scaffold in sorted(refactor.keys() - original.keys()):
        yield f"{label}: extra scaffold ID {scaffold!r} in refactor"
    for scaffold in sorted(original.keys() & refactor.keys()):
        left, right = original[scaffold], refactor[scaffold]
        if left == right:
            continue
        first = next(
            (i for i, (a, b) in enumerate(zip(left, right), 1) if a != b),
            min(len(left), len(right)) + 1,
        )
        if details:
            yield (
                f"{label}: {scaffold!r} differs at row {first}: "
                f"{left[first - 1:first]} != {right[first - 1:first]}"
            )
        else:
            yield (
                f"{label}: {scaffold!r} differs at base {first} "
                f"(original length {len(left)}, refactor length {len(right)})"
            )


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("original_prefix")
    parser.add_argument("refactor_prefix")
    args = parser.parse_args(argv)
    try:
        original_sequences, original_details = read_outputs(args.original_prefix)
        refactor_sequences, refactor_details = read_outputs(args.refactor_prefix)
    except (OSError, ValueError) as error:
        print(error, file=sys.stderr)
        return 2

    differences = (
        *compare(original_sequences, refactor_sequences, ".scaff_seqs"),
        *compare(original_details, refactor_details, ".gap_fill_detail", details=True),
    )
    if differences:
        print("\n".join(differences), file=sys.stderr)
        return 1
    print(f"Equivalent: {len(original_sequences)} scaffolds and gap_fill_detail records")
    return 0


if __name__ == "__main__":
    sys.exit(main())
