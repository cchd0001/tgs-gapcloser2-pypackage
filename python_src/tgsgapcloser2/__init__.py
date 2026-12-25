"""TGS-GapCloser2: full workflow and reusable file-backed gap-closing stages."""

from ._api import (
    AssemblyArtifacts, FilledAssembly, PreparedAlignment, RunResult, align_reads,
    correct_candidates, fill_gaps, generate_scaffolds, prepare_alignment, rerun_fill,
    run, select_candidates, split_scaffolds,
)
from ._config import CandidateOptions, CorrectionOptions, FillOptions, MappingOptions, PipelineOptions
from ._workflow.process import PipelineError

__all__ = [
    "AssemblyArtifacts", "CandidateOptions", "CorrectionOptions", "FillOptions", "FilledAssembly",
    "MappingOptions", "PipelineError", "PipelineOptions", "PreparedAlignment", "RunResult",
    "align_reads", "correct_candidates", "fill_gaps", "generate_scaffolds", "prepare_alignment",
    "rerun_fill", "run", "select_candidates", "split_scaffolds",
]
