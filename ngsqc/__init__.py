"""ngsqc: read-level quality metrics, trimming and auditable QC gates for FASTQ data."""
from .fastq import read_fastq, write_fastq
from .gates import FAIL, PASS, WARN, GateResult, QCVerdict, evaluate
from .metrics import (
    ReadMetrics,
    RunMetrics,
    decode_quality,
    find_adapter,
    mean_quality,
    read_metrics,
    run_metrics,
)
from .trim import TrimReport, TrimSettings, sliding_window_trim, trim_reads

__version__ = "0.1.0"

__all__ = [
    "FAIL",
    "PASS",
    "WARN",
    "GateResult",
    "QCVerdict",
    "ReadMetrics",
    "RunMetrics",
    "TrimReport",
    "TrimSettings",
    "decode_quality",
    "evaluate",
    "find_adapter",
    "mean_quality",
    "read_fastq",
    "read_metrics",
    "run_metrics",
    "sliding_window_trim",
    "trim_reads",
    "write_fastq",
]
