"""Read trimming and filtering, with every discarded read accounted for.

A QC step that silently removes reads is a QC step you cannot audit. Each filter
here records how many reads it removed and why, and the counts are asserted to
reconcile with the input.
"""
from __future__ import annotations

from dataclasses import dataclass, field

import numpy as np

from .metrics import decode_quality, find_adapter, mean_quality


@dataclass
class TrimSettings:
    """Thresholds, collected in one place so a run can record what it used."""

    adapter: str = ""
    quality_cutoff: int = 20
    window: int = 4
    min_length: int = 36
    max_n: int = 2
    min_mean_quality: float = 20.0

    def as_dict(self) -> dict[str, object]:
        return {
            "adapter": self.adapter,
            "quality_cutoff": self.quality_cutoff,
            "window": self.window,
            "min_length": self.min_length,
            "max_n": self.max_n,
            "min_mean_quality": self.min_mean_quality,
        }


@dataclass
class TrimReport:
    """What happened to every read in the input."""

    input_reads: int = 0
    kept: int = 0
    adapter_trimmed: int = 0
    quality_trimmed: int = 0
    dropped_short: int = 0
    dropped_n: int = 0
    dropped_quality: int = 0
    bases_in: int = 0
    bases_out: int = 0
    notes: list[str] = field(default_factory=list)

    def reconcile(self) -> bool:
        """Every input read is either kept or dropped for exactly one reason."""
        dropped = self.dropped_short + self.dropped_n + self.dropped_quality
        return self.kept + dropped == self.input_reads

    def as_dict(self) -> dict[str, object]:
        d = {
            "input_reads": self.input_reads,
            "kept": self.kept,
            "kept_fraction": round(self.kept / self.input_reads, 4) if self.input_reads else 0.0,
            "adapter_trimmed": self.adapter_trimmed,
            "quality_trimmed": self.quality_trimmed,
            "dropped_short": self.dropped_short,
            "dropped_n": self.dropped_n,
            "dropped_quality": self.dropped_quality,
            "bases_in": self.bases_in,
            "bases_out": self.bases_out,
            "bases_removed_fraction": (
                round(1 - self.bases_out / self.bases_in, 4) if self.bases_in else 0.0
            ),
            "reconciles": self.reconcile(),
        }
        if self.notes:
            d["notes"] = self.notes
        return d


def sliding_window_trim(qual: np.ndarray, cutoff: int, window: int) -> int:
    """Length to keep: trim from the 3' end once a window drops below cutoff.

    Returns the index to cut at. A sliding window is used rather than trimming at
    the first low base because single low-quality bases are common and cutting at
    them throws away usable sequence.
    """
    if window <= 0:
        raise ValueError("window must be positive")
    n = len(qual)
    if n < window:
        return n if float(np.mean(qual)) >= cutoff else 0
    for start in range(n - window + 1):
        if float(np.mean(qual[start:start + window])) < cutoff:
            return start
    return n


def trim_reads(reads: list[tuple[str, str, str]],
               settings: TrimSettings | None = None
               ) -> tuple[list[tuple[str, str, str]], TrimReport]:
    """Trim and filter a set of reads, returning the survivors and a full report."""
    settings = settings or TrimSettings()
    report = TrimReport(input_reads=len(reads))
    out: list[tuple[str, str, str]] = []

    for name, seq, qual in reads:
        if len(seq) != len(qual):
            raise ValueError(f"read {name}: sequence and quality differ in length")
        report.bases_in += len(seq)

        if settings.adapter:
            cut = find_adapter(seq.upper(), settings.adapter.upper())
            if cut is not None:
                seq, qual = seq[:cut], qual[:cut]
                report.adapter_trimmed += 1

        if seq:
            q = decode_quality(qual)
            keep = sliding_window_trim(q, settings.quality_cutoff, settings.window)
            if keep < len(seq):
                report.quality_trimmed += 1
            seq, qual = seq[:keep], qual[:keep]

        if len(seq) < settings.min_length:
            report.dropped_short += 1
            continue
        if seq.upper().count("N") > settings.max_n:
            report.dropped_n += 1
            continue
        if mean_quality(decode_quality(qual)) < settings.min_mean_quality:
            report.dropped_quality += 1
            continue

        report.kept += 1
        report.bases_out += len(seq)
        out.append((name, seq, qual))

    if not report.reconcile():  # pragma: no cover - guards a logic error
        raise RuntimeError("read accounting does not balance")
    if report.input_reads and report.kept / report.input_reads < 0.5:
        report.notes.append(
            f"only {report.kept / report.input_reads:.0%} of reads survived; check the "
            "adapter sequence and the quality cutoff before using this output"
        )
    return out, report
