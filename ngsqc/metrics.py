"""Per-read and per-run quality metrics from FASTQ data.

Quality scores are read as Phred+33. Everything downstream of a sequencing run
inherits whatever this step misses, so the metrics here are the ones that decide
whether a run is usable: base quality along the read, adapter read-through,
duplication, and per-base composition.
"""
from __future__ import annotations

from collections import Counter
from dataclasses import dataclass, field

import numpy as np

PHRED_OFFSET = 33


def phred_to_error(q: np.ndarray) -> np.ndarray:
    """Convert Phred scores to error probabilities."""
    return 10.0 ** (-np.asarray(q, dtype=float) / 10.0)


def mean_quality(q: np.ndarray) -> float:
    """Mean read quality.

    Averaging Phred scores directly overstates quality, because Phred is a log
    scale: a read of Q40 and Q10 bases is not a Q25 read. The error
    probabilities are averaged and converted back, which is the quantity that
    actually predicts how many bases are wrong.
    """
    q = np.asarray(q, dtype=float)
    if q.size == 0:
        return 0.0
    mean_err = float(np.mean(phred_to_error(q)))
    if mean_err <= 0:
        return 60.0
    return float(-10.0 * np.log10(mean_err))


def decode_quality(qual: str) -> np.ndarray:
    """Phred+33 quality string to integer scores."""
    arr = np.frombuffer(qual.encode("ascii"), dtype=np.uint8).astype(int) - PHRED_OFFSET
    if np.any(arr < 0) or np.any(arr > 93):
        raise ValueError("quality string is not valid Phred+33")
    return arr


@dataclass
class ReadMetrics:
    """What one read looks like."""

    name: str
    length: int
    mean_q: float
    min_q: int
    n_count: int
    gc: float
    adapter_at: int | None = None

    @property
    def has_adapter(self) -> bool:
        return self.adapter_at is not None


@dataclass
class RunMetrics:
    """Aggregate metrics for a whole run."""

    n_reads: int
    total_bases: int
    mean_q: float
    q30_fraction: float
    mean_length: float
    gc_mean: float
    n_fraction: float
    adapter_fraction: float
    duplicate_fraction: float
    per_cycle_q: list[float] = field(default_factory=list)
    per_cycle_n: list[float] = field(default_factory=list)

    def as_dict(self) -> dict[str, object]:
        return {
            "n_reads": self.n_reads,
            "total_bases": self.total_bases,
            "mean_q": round(self.mean_q, 3),
            "q30_fraction": round(self.q30_fraction, 4),
            "mean_length": round(self.mean_length, 2),
            "gc_mean": round(self.gc_mean, 4),
            "n_fraction": round(self.n_fraction, 6),
            "adapter_fraction": round(self.adapter_fraction, 4),
            "duplicate_fraction": round(self.duplicate_fraction, 4),
        }


def find_adapter(seq: str, adapter: str, min_overlap: int = 8,
                 max_mismatch_rate: float = 0.15) -> int | None:
    """Position where adapter read-through starts, or None.

    Scans from the 5' side for the earliest match, including partial adapter at
    the very end of the read, which is the common case when the insert is only
    slightly shorter than the read.
    """
    if not adapter or min_overlap <= 0:
        return None
    n, m = len(seq), len(adapter)
    for start in range(n):
        overlap = min(m, n - start)
        if overlap < min(min_overlap, m):
            break
        window = seq[start:start + overlap]
        probe = adapter[:overlap]
        mismatches = sum(1 for a, b in zip(window, probe) if a != b)
        if mismatches <= max_mismatch_rate * overlap:
            return start
    return None


def read_metrics(name: str, seq: str, qual: str, adapter: str = "") -> ReadMetrics:
    """Metrics for a single read."""
    if len(seq) != len(qual):
        raise ValueError(f"read {name}: sequence and quality differ in length")
    q = decode_quality(qual)
    counts = Counter(seq.upper())
    gc = counts["G"] + counts["C"]
    at_gc = gc + counts["A"] + counts["T"]
    return ReadMetrics(
        name=name,
        length=len(seq),
        mean_q=mean_quality(q),
        min_q=int(q.min()) if q.size else 0,
        n_count=counts["N"],
        gc=gc / at_gc if at_gc else 0.0,
        adapter_at=find_adapter(seq.upper(), adapter.upper()) if adapter else None,
    )


def run_metrics(reads: list[tuple[str, str, str]], adapter: str = "") -> RunMetrics:
    """Aggregate metrics across a run.

    Duplicates are counted on the first 50 bases, the convention FastQC uses: a
    full-length comparison undercounts duplicates whose tails differ by sequencing
    error alone.
    """
    if not reads:
        raise ValueError("no reads given")

    per_read = [read_metrics(n, s, q, adapter) for n, s, q in reads]
    lengths = [r.length for r in per_read]
    max_len = max(lengths)

    cycle_q_sum = np.zeros(max_len)
    cycle_q_n = np.zeros(max_len)
    cycle_n_count = np.zeros(max_len)
    q30 = 0
    total_bases = 0

    for (_, seq, qual), rm in zip(reads, per_read):
        q = decode_quality(qual)
        cycle_q_sum[:len(q)] += q
        cycle_q_n[:len(q)] += 1
        q30 += int(np.sum(q >= 30))
        total_bases += len(q)
        for i, base in enumerate(seq.upper()):
            if base == "N":
                cycle_n_count[i] += 1
        _ = rm

    seen = Counter(s[:50] for _, s, _ in reads)
    duplicated = sum(c - 1 for c in seen.values() if c > 1)

    with np.errstate(invalid="ignore", divide="ignore"):
        per_cycle_q = np.where(cycle_q_n > 0, cycle_q_sum / cycle_q_n, np.nan)
        per_cycle_n = np.where(cycle_q_n > 0, cycle_n_count / cycle_q_n, np.nan)

    all_q = np.concatenate([decode_quality(q) for _, _, q in reads])

    return RunMetrics(
        n_reads=len(reads),
        total_bases=total_bases,
        mean_q=mean_quality(all_q),
        q30_fraction=q30 / total_bases if total_bases else 0.0,
        mean_length=float(np.mean(lengths)),
        gc_mean=float(np.mean([r.gc for r in per_read])),
        n_fraction=sum(r.n_count for r in per_read) / total_bases if total_bases else 0.0,
        adapter_fraction=sum(1 for r in per_read if r.has_adapter) / len(per_read),
        duplicate_fraction=duplicated / len(reads),
        per_cycle_q=[float(v) for v in per_cycle_q],
        per_cycle_n=[float(v) for v in per_cycle_n],
    )
