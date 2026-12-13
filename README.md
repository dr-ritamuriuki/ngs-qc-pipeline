# ngs-qc-pipeline

Read-level quality metrics, trimming and QC gates for FASTQ data, with every
discarded read accounted for.

Everything downstream of a sequencing run inherits whatever QC misses. The design
principle here is that a QC step which silently removes reads cannot be audited,
so each filter records how many reads it removed and why, and the counts are
asserted to reconcile with the input. `reconciles: true` appears in every report;
if it were ever false the run would raise rather than return.

## What it checks

Six gates, each returning the observed value, the threshold applied and a
sentence — not a bare pass or fail:

| Gate | Warn | Fail |
|---|---|---|
| Q30 fraction | below 80% | below 70% |
| Mean quality | below Q30 | below Q25 |
| N fraction | above 0.1% | above 1% |
| Adapter read-through | above 10% | above 30% |
| Duplication | above 30% | above 60% |
| GC content | outside 35–65% | — |

Thresholds are defaults chosen to be reasonable, not values derived from outcome
data. They sit together in `gates.DEFAULTS` so a facility with its own standards
can change them deliberately and record that it did.

## Two details that change the numbers

**Mean quality is computed in error space.** Averaging Phred scores directly
overstates quality, because Phred is a log scale: a read of Q40 and Q10 bases is
not a Q25 read. The error probabilities are averaged and converted back, which is
the quantity that actually predicts how many bases are wrong. The test suite
pins this.

**Duplicates are counted on the first 50 bases**, the FastQC convention. A
full-length comparison undercounts duplicates whose tails differ by sequencing
error alone.

## Results on generated runs

`scripts/make_figures.py` builds four runs with different known problems and puts
each through the gates.

| Scenario | Verdict | Gate that failed | Q30 before → after | Reads kept | Bases removed |
|---|---|---|---|---|---|
| clean | pass | — | 0.995 → 0.995 | 100% | 0.2% |
| adapter-heavy | fail | adapter | 0.922 → 0.932 | 100% | 3.0% |
| quality-drop | fail | Q30, mean quality | 0.200 → 0.426 | 95.9% | 54.9% |
| over-amplified | fail | duplication | 0.922 → 0.922 | 100% | 0.3% |

Each scenario fails exactly the gate its defect corresponds to, and no others.
The quality-drop row is the one worth reading closely: trimming more than doubles
the Q30 fraction, and it does so by discarding **55% of all bases**. That is the
trade-off the report is there to make visible. A pipeline that reported only the
improved Q30 would look like it had fixed the run.

![Per-cycle quality](figures/fig1_per_cycle_quality.png)
![Gate outcomes](figures/fig2_gates.png)
![Trimming trade-off](figures/fig3_trimming.png)

## Install and run

```bash
make install
make test        # 39 tests
make figures
```

```bash
ngsqc reads.fastq.gz --report qc.json
ngsqc reads.fastq.gz --trim-to clean.fastq.gz --report qc.json
```

The exit code is 0 for pass, 1 for warn with `--fail-on-warn`, and 2 for fail, so
it drops into a workflow without parsing the report.

```python
from ngsqc import evaluate, run_metrics, trim_reads, TrimSettings

metrics = run_metrics(reads, adapter="AGATCGGAAGAGC")
verdict = evaluate(metrics)
kept, report = trim_reads(reads, TrimSettings(adapter="AGATCGGAAGAGC"))
assert report.reconcile()
```

## Limitations

- Single-end only. Paired-end QC needs the mate relationship, and trimming pairs
  independently breaks it.
- Trimming cuts at the start of the first failing window, the Trimmomatic
  convention. A little good sequence at the boundary is given up to avoid
  carrying the bad tail forward.
- Duplicate detection is sequence-based, not alignment-based, so it cannot
  distinguish PCR duplicates from genuinely identical fragments. For amplicon
  libraries a high duplicate fraction is expected rather than a defect, which is
  why that gate warns rather than fails at moderate levels.
- One adapter sequence at a time, matched with a mismatch tolerance rather than
  a full local alignment.
- The runs in the figures are simulated and labelled as such.

## Licence

MIT. Author: Rita Muriuki ([ORCID 0009-0006-6752-0715](https://orcid.org/0009-0006-6752-0715)).
