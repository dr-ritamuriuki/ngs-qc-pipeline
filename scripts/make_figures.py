#!/usr/bin/env python3
"""Generate runs of known quality, QC them, and plot what the gates see."""
from __future__ import annotations

import json
from pathlib import Path

import matplotlib
import numpy as np

matplotlib.use("Agg")
import matplotlib.pyplot as plt

from ngsqc import TrimSettings, evaluate, run_metrics, trim_reads

ROOT = Path(__file__).resolve().parents[1]
FIGDIR = ROOT / "figures"
FIGDIR.mkdir(exist_ok=True)

TEAL, CORAL, BLUE, PURPLE = "#0a8f80", "#e0562f", "#3a63d0", "#8b4bb5"
ADAPTER = "AGATCGGAAGAGC"


def simulate_run(n_reads: int, length: int = 150, quality_decay: float = 0.08,
                 start_q: int = 38, adapter_rate: float = 0.05,
                 duplicate_rate: float = 0.05, n_rate: float = 0.0005,
                 seed: int = 0) -> list[tuple[str, str, str]]:
    """A run with quality falling along the read, as a real run does.

    Quality decay is the dominant real-world pattern: the last cycles of a read
    are the worst, which is why trimming is done from the 3' end.
    """
    rng = np.random.default_rng(seed)
    bases = np.array(list("ACGT"))
    reads: list[tuple[str, str, str]] = []
    pool: list[str] = []

    for i in range(n_reads):
        if pool and rng.random() < duplicate_rate:
            seq = list(pool[rng.integers(len(pool))])
        else:
            insert = length - (len(ADAPTER) if rng.random() < adapter_rate else 0)
            seq = list(rng.choice(bases, size=insert))
            if insert < length:
                seq = seq + list(ADAPTER[:length - insert])
            if len(pool) < 200:
                pool.append("".join(seq))

        cycle = np.arange(len(seq))
        q = start_q - quality_decay * cycle + rng.normal(0, 1.5, size=len(seq))
        q = np.clip(np.round(q), 2, 41).astype(int)

        for j in range(len(seq)):
            if rng.random() < n_rate:
                seq[j] = "N"
                q[j] = 2

        reads.append((f"read{i:06d}", "".join(seq),
                      "".join(chr(int(v) + 33) for v in q)))
    return reads


def main() -> None:
    scenarios = {
        "clean": {"quality_decay": 0.04, "start_q": 38, "adapter_rate": 0.02,
                  "duplicate_rate": 0.03, "n_rate": 0.0002},
        "adapter-heavy": {"quality_decay": 0.05, "start_q": 37, "adapter_rate": 0.35,
                          "duplicate_rate": 0.05, "n_rate": 0.0003},
        "quality-drop": {"quality_decay": 0.22, "start_q": 36, "adapter_rate": 0.04,
                         "duplicate_rate": 0.05, "n_rate": 0.001},
        "over-amplified": {"quality_decay": 0.05, "start_q": 37, "adapter_rate": 0.03,
                           "duplicate_rate": 0.70, "n_rate": 0.0004},
    }

    summary = {}
    per_cycle = {}
    for i, (name, kw) in enumerate(scenarios.items()):
        reads = simulate_run(4000, seed=10 + i, **kw)
        before = run_metrics(reads, adapter=ADAPTER)
        verdict = evaluate(before)
        kept, report = trim_reads(reads, TrimSettings(adapter=ADAPTER))
        after = run_metrics(kept, adapter=ADAPTER) if kept else None

        per_cycle[name] = before.per_cycle_q
        summary[name] = {
            "before": before.as_dict(),
            "verdict": verdict.as_dict(),
            "trimming": report.as_dict(),
            "after": after.as_dict() if after else None,
        }

    # Figure 1: quality along the read, the pattern trimming responds to.
    fig, ax = plt.subplots(figsize=(7.6, 4.2))
    for (name, q), colour in zip(per_cycle.items(), (TEAL, CORAL, BLUE, PURPLE)):
        ax.plot(range(1, len(q) + 1), q, lw=2, color=colour, label=name)
    ax.axhline(30, color="#888", lw=1, ls="--")
    ax.text(2, 30.6, "Q30", color="#666", fontsize=9)
    ax.set_xlabel("cycle")
    ax.set_ylabel("mean quality")
    ax.set_title("Quality along the read, by scenario")
    ax.legend(frameon=False, fontsize=9)
    ax.spines[["top", "right"]].set_visible(False)
    fig.tight_layout()
    fig.savefig(FIGDIR / "fig1_per_cycle_quality.png", dpi=150)
    plt.close(fig)

    # Figure 2: what each gate said, as a grid.
    names = list(scenarios)
    gate_names = [g["name"] for g in summary[names[0]]["verdict"]["gates"]]
    grid = np.zeros((len(names), len(gate_names)))
    code = {"pass": 0, "warn": 1, "fail": 2}
    for i, n in enumerate(names):
        for j, g in enumerate(summary[n]["verdict"]["gates"]):
            grid[i, j] = code[g["status"]]

    fig, ax = plt.subplots(figsize=(8.0, 3.4))
    cmap = matplotlib.colors.ListedColormap([TEAL, "#e8b931", CORAL])
    ax.imshow(grid, cmap=cmap, vmin=0, vmax=2, aspect="auto")
    ax.set_xticks(range(len(gate_names)))
    ax.set_xticklabels(gate_names, rotation=30, ha="right", fontsize=9)
    ax.set_yticks(range(len(names)))
    ax.set_yticklabels(names, fontsize=9)
    for i in range(len(names)):
        for j in range(len(gate_names)):
            ax.text(j, i, ["pass", "warn", "fail"][int(grid[i, j])],
                    ha="center", va="center", fontsize=8, color="white")
    ax.set_title("Gate outcomes by scenario")
    fig.tight_layout()
    fig.savefig(FIGDIR / "fig2_gates.png", dpi=150)
    plt.close(fig)

    # Figure 3: what trimming cost and recovered.
    fig, ax = plt.subplots(figsize=(7.6, 4.2))
    x = np.arange(len(names))
    kept = [summary[n]["trimming"]["kept_fraction"] for n in names]
    q30_before = [summary[n]["before"]["q30_fraction"] for n in names]
    q30_after = [summary[n]["after"]["q30_fraction"] if summary[n]["after"] else 0
                 for n in names]
    ax.bar(x - 0.26, q30_before, 0.25, label="Q30 before", color=BLUE)
    ax.bar(x, q30_after, 0.25, label="Q30 after trimming", color=TEAL)
    ax.bar(x + 0.26, kept, 0.25, label="reads kept", color=CORAL)
    ax.set_xticks(x)
    ax.set_xticklabels(names, fontsize=9)
    ax.set_ylim(0, 1.05)
    ax.set_ylabel("fraction")
    ax.set_title("What trimming recovers, and what it costs")
    ax.legend(frameon=False, fontsize=9)
    ax.spines[["top", "right"]].set_visible(False)
    fig.tight_layout()
    fig.savefig(FIGDIR / "fig3_trimming.png", dpi=150)
    plt.close(fig)

    results = {
        "scenarios": {
            n: {
                "verdict": summary[n]["verdict"]["status"],
                "failed_gates": [g["name"] for g in summary[n]["verdict"]["gates"]
                                 if g["status"] == "fail"],
                "q30_before": summary[n]["before"]["q30_fraction"],
                "q30_after": summary[n]["after"]["q30_fraction"] if summary[n]["after"] else None,
                "reads_kept_fraction": summary[n]["trimming"]["kept_fraction"],
                "bases_removed_fraction": summary[n]["trimming"]["bases_removed_fraction"],
                "accounting_reconciles": summary[n]["trimming"]["reconciles"],
            }
            for n in names
        }
    }
    (ROOT / "results.json").write_text(json.dumps(results, indent=2))
    print(json.dumps(results, indent=2))


if __name__ == "__main__":
    main()
