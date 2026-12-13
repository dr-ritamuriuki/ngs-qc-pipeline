"""Pass/warn/fail gates for a run, each stating the threshold it applied.

A gate that returns only pass or fail hides the thing the analyst needs: how far
from the threshold the run sits, and which threshold it was. Every gate here
returns the observed value, the threshold and a sentence.
"""
from __future__ import annotations

from dataclasses import dataclass

from .metrics import RunMetrics

PASS, WARN, FAIL = "pass", "warn", "fail"


@dataclass
class GateResult:
    name: str
    status: str
    observed: float
    threshold: float
    message: str


@dataclass
class QCVerdict:
    """The overall call, plus every gate that produced it."""

    status: str
    gates: list[GateResult]

    @property
    def failures(self) -> list[GateResult]:
        return [g for g in self.gates if g.status == FAIL]

    @property
    def warnings(self) -> list[GateResult]:
        return [g for g in self.gates if g.status == WARN]

    def as_dict(self) -> dict[str, object]:
        return {
            "status": self.status,
            "gates": [
                {
                    "name": g.name,
                    "status": g.status,
                    "observed": round(g.observed, 4),
                    "threshold": g.threshold,
                    "message": g.message,
                }
                for g in self.gates
            ],
        }


# Thresholds are defaults chosen to be reasonable, not values derived from
# outcome data. They are collected here so a facility with its own standards can
# change them deliberately and record that it did.
DEFAULTS = {
    "min_q30_fraction": (0.80, 0.70),       # (warn below, fail below)
    "max_n_fraction": (0.001, 0.01),        # (warn above, fail above)
    "max_adapter_fraction": (0.10, 0.30),
    "max_duplicate_fraction": (0.30, 0.60),
    "min_mean_q": (30.0, 25.0),
    "gc_window": (0.35, 0.65),
}


def _band(value: float, warn: float, fail: float, higher_is_better: bool) -> str:
    if higher_is_better:
        if value < fail:
            return FAIL
        return WARN if value < warn else PASS
    if value > fail:
        return FAIL
    return WARN if value > warn else PASS


def evaluate(metrics: RunMetrics, thresholds: dict | None = None) -> QCVerdict:
    """Apply every gate and combine them into one verdict."""
    t = {**DEFAULTS, **(thresholds or {})}
    gates: list[GateResult] = []

    warn, fail = t["min_q30_fraction"]
    status = _band(metrics.q30_fraction, warn, fail, True)
    gates.append(GateResult(
        "q30_fraction", status, metrics.q30_fraction, warn,
        f"{metrics.q30_fraction:.1%} of bases are Q30 or better "
        f"(warn below {warn:.0%}, fail below {fail:.0%})"))

    warn, fail = t["min_mean_q"]
    status = _band(metrics.mean_q, warn, fail, True)
    gates.append(GateResult(
        "mean_quality", status, metrics.mean_q, warn,
        f"mean quality Q{metrics.mean_q:.1f} (warn below Q{warn:.0f})"))

    warn, fail = t["max_n_fraction"]
    status = _band(metrics.n_fraction, warn, fail, False)
    gates.append(GateResult(
        "n_fraction", status, metrics.n_fraction, warn,
        f"{metrics.n_fraction:.3%} of bases are N (warn above {warn:.1%})"))

    warn, fail = t["max_adapter_fraction"]
    status = _band(metrics.adapter_fraction, warn, fail, False)
    gates.append(GateResult(
        "adapter", status, metrics.adapter_fraction, warn,
        f"{metrics.adapter_fraction:.1%} of reads contain adapter "
        f"(warn above {warn:.0%}); trimming is advisable before alignment"))

    warn, fail = t["max_duplicate_fraction"]
    status = _band(metrics.duplicate_fraction, warn, fail, False)
    gates.append(GateResult(
        "duplication", status, metrics.duplicate_fraction, warn,
        f"{metrics.duplicate_fraction:.1%} of reads are duplicates "
        f"(warn above {warn:.0%}); expected to be high for amplicon libraries"))

    lo, hi = t["gc_window"]
    inside = lo <= metrics.gc_mean <= hi
    gates.append(GateResult(
        "gc_content", PASS if inside else WARN, metrics.gc_mean, lo,
        f"mean GC {metrics.gc_mean:.1%} "
        f"({'inside' if inside else 'outside'} the {lo:.0%}-{hi:.0%} window)"))

    if any(g.status == FAIL for g in gates):
        overall = FAIL
    elif any(g.status == WARN for g in gates):
        overall = WARN
    else:
        overall = PASS
    return QCVerdict(status=overall, gates=gates)
