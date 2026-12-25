"""Immutable, explicit options for the public Python API."""

from dataclasses import dataclass, field
import math
from pathlib import Path
import re
from typing import Literal

from ._workflow.pipeline import LONG_READ_ARGS

PathLike = str | Path
ReadType = Literal["ont", "pb", "hifi"]


def integer(name, value, minimum=1):
    if type(value) is not int or not minimum <= value <= 2**31 - 1:
        raise ValueError(f"{name} must be an integer in [{minimum}, {2**31 - 1}]")


@dataclass(frozen=True, slots=True)
class MappingOptions:
    """Long-read minimap2 options. ``arguments`` replaces the selected preset."""

    read_type: ReadType = "ont"
    threads: int = 16
    arguments: tuple[str, ...] | None = None
    minimap2: PathLike | None = None
    keep_raw_paf: bool = False

    def __post_init__(self):
        if self.read_type not in LONG_READ_ARGS:
            raise ValueError("read_type must be ont, pb or hifi")
        integer("threads", self.threads)
        if self.arguments is not None:
            if isinstance(self.arguments, (str, bytes)):
                raise ValueError("arguments must be a sequence of argv tokens, not a shell string")
            values = tuple(self.arguments)
            if any(not isinstance(value, str) or not value or "\0" in value for value in values):
                raise ValueError("arguments must contain nonempty strings without NULs")
            object.__setattr__(self, "arguments", values)

    def argv(self):
        return tuple(LONG_READ_ARGS[self.read_type].split()) if self.arguments is None else self.arguments


@dataclass(frozen=True, slots=True)
class CandidateOptions:
    min_reads: int = 1
    max_reads: int = -1
    max_candidates: int = 200

    def __post_init__(self):
        integer("min_reads", self.min_reads)
        integer("max_reads", self.max_reads, -1)
        integer("max_candidates", self.max_candidates, -1)


@dataclass(frozen=True, slots=True)
class FillOptions:
    """Final gap-fill filters only; changing these does not invalidate a prepared PAF."""

    min_match: int | None = None
    min_identity: float | None = None
    gap_size_check: bool = False

    def __post_init__(self):
        if self.min_match is not None:
            integer("min_match", self.min_match, 0)
        if self.min_identity is not None and (not isinstance(self.min_identity, (int, float))
                                               or not 0.0 <= self.min_identity <= 1.0
                                               or not math.isfinite(self.min_identity)):
            raise ValueError("min_identity must be a finite fraction between 0 and 1")

    def thresholds(self, read_type):
        return (self.min_match if self.min_match is not None else (300 if read_type == "ont" else 200),
                self.min_identity if self.min_identity is not None else (0.3 if read_type == "ont" else 0.2))


@dataclass(frozen=True, slots=True)
class CorrectionOptions:
    """Correction is opt-in from Python. Racon and Pilon tools are not bundled."""

    mode: Literal["none", "racon", "pilon"] = "none"
    chunks: int = 3
    jobs: int = 1
    rounds: int | None = None
    racon: PathLike = "racon"
    ngs: PathLike | None = None
    pilon: PathLike | None = None
    java: PathLike = "java"
    samtools: PathLike = "samtools"
    pilon_memory: str = "300G"

    def __post_init__(self):
        if self.mode not in ("none", "racon", "pilon"):
            raise ValueError("correction mode must be none, racon or pilon")
        integer("chunks", self.chunks)
        integer("jobs", self.jobs)
        if self.rounds is not None:
            integer("rounds", self.rounds)
        if self.mode == "pilon" and not re.fullmatch(r"[1-9][0-9]*[mMgG]", self.pilon_memory):
            raise ValueError("pilon_memory must be a positive amount followed by M or G")


@dataclass(frozen=True, slots=True)
class PipelineOptions:
    mapping: MappingOptions = field(default_factory=MappingOptions)
    candidates: CandidateOptions = field(default_factory=CandidateOptions)
    correction: CorrectionOptions = field(default_factory=CorrectionOptions)
    fill: FillOptions = field(default_factory=FillOptions)
    keep_alignments: bool = True
