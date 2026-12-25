"""Validate the two native seqgen outputs before publishing them."""


DETAIL_COLUMNS = {b"S": 5, b"N": 3, b"F": 3}


def _records(path):
    key = None
    with path.open("rb") as handle:
        for number, raw in enumerate(handle, 1):
            line = raw.rstrip(b"\r\n")
            if not line:
                continue
            if line.startswith(b">"):
                key = line[1:].strip()
                if not key:
                    raise ValueError(f"{path}:{number}: missing scaffold name")
                yield number, key, None
            elif key is None:
                raise ValueError(f"{path}:{number}: data before first scaffold header")
            else:
                yield number, key, line


def _scaffold_lengths(path):
    lengths = {}
    for number, key, line in _records(path):
        if line is None:
            if key in lengths:
                raise ValueError(f"{path}:{number}: duplicate scaffold {key!r}")
            lengths[key] = 0
        else:
            if any(char in line for char in (b" ", b"\t", b"\x00")):
                raise ValueError(f"{path}:{number}: invalid whitespace in scaffold sequence")
            lengths[key] += len(line)
    if not lengths:
        raise ValueError(f"{path}: no scaffold records")
    return lengths


def _decimal(field):
    if not field.isdigit():
        raise ValueError("expected an unsigned decimal coordinate")
    return int(field)


def validate_result_pair(fasta, detail):
    """Check IDs and coverage using one length per scaffold, not loaded sequences.

    The native detail file uses closed 1-based output intervals. The .scaff_seqs
    and detail files may order scaffold names differently. A legacy empty
    scaffold is accepted only if the matching detail record is also empty.
    """
    lengths = _scaffold_lengths(fasta)
    current = None
    covered = 0

    def finish_scaffold():
        if current is not None and lengths.pop(current) != covered:
            raise ValueError(f"{detail}: coverage for {current!r} does not match FASTA length")

    for number, key, line in _records(detail):
        if line is None:
            finish_scaffold()
            if key not in lengths:
                raise ValueError(f"{detail}:{number}: unknown or duplicate scaffold {key!r}")
            current, covered = key, 0
            continue

        fields = line.split()
        try:
            size = DETAIL_COLUMNS.get(fields[2]) if len(fields) >= 3 else None
            if len(fields) != size:
                raise ValueError("invalid gap detail row")
            start, end = (_decimal(field) for field in fields[:2])
            if covered + 1 != start or end < start or end > lengths[key]:
                raise ValueError("invalid or noncontiguous output interval")
            if size == 5:
                original_start, original_end = (_decimal(field) for field in fields[3:])
                if not original_start or original_end - original_start != end - start:
                    raise ValueError("invalid source interval")
            covered = end
        except ValueError as error:
            raise ValueError(f"{detail}:{number}: {error}") from error

    finish_scaffold()
    if lengths:
        raise ValueError(f"{detail}: missing detail for scaffold {next(iter(lengths))!r}")
