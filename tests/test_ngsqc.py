"""Tests for ngsqc."""
from __future__ import annotations

import numpy as np
import pytest

from ngsqc import (
    FAIL,
    PASS,
    WARN,
    TrimSettings,
    decode_quality,
    evaluate,
    find_adapter,
    mean_quality,
    read_fastq,
    read_metrics,
    run_metrics,
    sliding_window_trim,
    trim_reads,
    write_fastq,
)

ADAPTER = "AGATCGGAAGAGC"


_RNG = np.random.default_rng(0)


def good_read(name: str, length: int = 100, q: int = 38, unique: bool = False):
    """A synthetic read. unique=True varies the sequence so it is not a duplicate."""
    if unique:
        seq = "".join(_RNG.choice(list("ACGT"), size=length))
    else:
        seq = ("ACGT" * (length // 4 + 1))[:length]
    qual = chr(q + 33) * length
    return (name, seq, qual)


def make_run(n: int = 200, **kw):
    return [good_read(f"r{i}", **kw) for i in range(n)]


# --- quality arithmetic ------------------------------------------------------

def test_phred_decoding():
    assert list(decode_quality("!I")) == [0, 40]


def test_invalid_quality_string_raises():
    with pytest.raises(ValueError):
        decode_quality("\x01")


def test_mean_quality_is_computed_in_error_space():
    # Q40 and Q10 averaged in error space is far below their arithmetic mean of 25.
    q = np.array([40, 10])
    assert mean_quality(q) < 20
    assert mean_quality(q) > 10


def test_mean_quality_of_uniform_scores_is_that_score():
    assert mean_quality(np.array([30, 30, 30])) == pytest.approx(30.0)


def test_mean_quality_of_nothing_is_zero():
    assert mean_quality(np.array([])) == 0.0


# --- adapters ----------------------------------------------------------------

def test_adapter_is_found_at_the_right_offset():
    seq = "ACGTACGTAC" + ADAPTER
    assert find_adapter(seq, ADAPTER) == 10


def test_partial_adapter_at_the_read_end_is_found():
    seq = "ACGTACGTAC" + ADAPTER[:9]
    assert find_adapter(seq, ADAPTER) == 10


def test_adapter_tolerates_one_mismatch():
    mutated = "A" + ADAPTER[1:]
    seq = "ACGTACGTAC" + mutated
    assert find_adapter(seq, ADAPTER) == 10


def test_no_adapter_returns_none():
    assert find_adapter("ACGT" * 20, ADAPTER) is None


def test_empty_adapter_returns_none():
    assert find_adapter("ACGTACGT", "") is None


# --- per-read and per-run metrics --------------------------------------------

def test_read_metrics_lengths_and_gc():
    m = read_metrics("r", "GGCC", "IIII")
    assert m.length == 4
    assert m.gc == pytest.approx(1.0)


def test_mismatched_sequence_and_quality_raise():
    with pytest.raises(ValueError):
        read_metrics("r", "ACGT", "II")


def test_run_metrics_counts_every_base():
    reads = make_run(10, length=50)
    m = run_metrics(reads)
    assert m.n_reads == 10
    assert m.total_bases == 500


def test_q30_fraction_is_one_for_a_high_quality_run():
    m = run_metrics(make_run(20, q=38))
    assert m.q30_fraction == 1.0


def test_q30_fraction_is_zero_for_a_low_quality_run():
    m = run_metrics(make_run(20, q=12))
    assert m.q30_fraction == 0.0


def test_duplicates_are_detected():
    # Every read is identical, so all but one are duplicates.
    m = run_metrics(make_run(10))
    assert m.duplicate_fraction == pytest.approx(0.9)


def test_adapter_fraction_is_reported():
    reads = [("a", "ACGTACGTAC" + ADAPTER, "I" * 23), ("b", "ACGT" * 6, "I" * 24)]
    m = run_metrics(reads, adapter=ADAPTER)
    assert m.adapter_fraction == pytest.approx(0.5)


def test_empty_run_raises():
    with pytest.raises(ValueError):
        run_metrics([])


def test_per_cycle_quality_has_one_entry_per_cycle():
    m = run_metrics(make_run(5, length=40))
    assert len(m.per_cycle_q) == 40


# --- trimming ----------------------------------------------------------------

def test_sliding_window_keeps_a_clean_read_whole():
    q = np.full(100, 38)
    assert sliding_window_trim(q, 20, 4) == 100


def test_sliding_window_cuts_at_the_bad_tail():
    q = np.concatenate([np.full(60, 38), np.full(40, 5)])
    # The cut lands at the start of the first window whose mean falls below the
    # cutoff, which is the Trimmomatic convention: a little good sequence at the
    # boundary is given up to avoid carrying the bad tail forward.
    assert sliding_window_trim(q, 20, 4) == 59


def test_sliding_window_tolerates_an_isolated_bad_base():
    q = np.full(100, 38)
    q[50] = 2
    # One bad base in a window of four does not drag the mean below 20.
    assert sliding_window_trim(q, 20, 4) == 100


def test_zero_window_raises():
    with pytest.raises(ValueError):
        sliding_window_trim(np.full(10, 30), 20, 0)


def test_trimming_removes_the_adapter():
    reads = [("a", "ACGTACGTACGTACGTACGTACGTACGTACGTACGTACGT" + ADAPTER,
              "I" * (40 + len(ADAPTER)))]
    out, report = trim_reads(reads, TrimSettings(adapter=ADAPTER, min_length=10))
    assert out[0][1] == "ACGTACGTACGTACGTACGTACGTACGTACGTACGTACGT"
    assert report.adapter_trimmed == 1


def test_short_reads_are_dropped_and_counted():
    reads = [("a", "ACGT", "IIII")]
    out, report = trim_reads(reads, TrimSettings(min_length=36))
    assert out == []
    assert report.dropped_short == 1


def test_reads_with_too_many_ns_are_dropped():
    reads = [("a", "N" * 50, "I" * 50)]
    _, report = trim_reads(reads, TrimSettings(max_n=2, min_length=10))
    assert report.dropped_n == 1


def test_low_quality_reads_are_dropped():
    reads = [("a", "ACGT" * 15, chr(5 + 33) * 60)]
    _, report = trim_reads(reads, TrimSettings(min_length=10, quality_cutoff=0,
                                               min_mean_quality=20))
    assert report.dropped_quality == 1


def test_every_read_is_accounted_for():
    reads = make_run(50) + [("short", "ACGT", "IIII"), ("ns", "N" * 60, "I" * 60)]
    _, report = trim_reads(reads, TrimSettings(adapter=ADAPTER))
    assert report.reconcile()
    assert report.input_reads == 52


def test_a_harsh_filter_adds_a_note():
    reads = [("a", "ACGT", "IIII")] * 10
    _, report = trim_reads(reads, TrimSettings(min_length=36))
    assert report.notes


def test_trim_rejects_mismatched_records():
    with pytest.raises(ValueError):
        trim_reads([("a", "ACGT", "II")])


# --- gates --------------------------------------------------------------------

def test_a_clean_run_passes():
    reads = [good_read(f"u{i}", q=38, unique=True) for i in range(80)]
    verdict = evaluate(run_metrics(reads))
    assert verdict.status in (PASS, WARN), [g.message for g in verdict.failures]
    assert not verdict.failures


def test_an_all_duplicate_run_is_flagged():
    verdict = evaluate(run_metrics(make_run(50, q=38)))
    assert any(g.name == "duplication" and g.status == FAIL for g in verdict.gates)


def test_a_low_quality_run_fails():
    verdict = evaluate(run_metrics(make_run(50, q=10)))
    assert verdict.status == FAIL
    assert any(g.name == "q30_fraction" for g in verdict.failures)


def test_every_gate_reports_its_threshold_and_a_message():
    verdict = evaluate(run_metrics(make_run(20)))
    assert len(verdict.gates) == 6
    for g in verdict.gates:
        assert g.message
        assert g.status in (PASS, WARN, FAIL)


def test_thresholds_can_be_overridden():
    metrics = run_metrics(make_run(20, q=38))
    strict = evaluate(metrics, {"min_q30_fraction": (1.1, 1.05)})
    assert strict.status == FAIL


# --- FASTQ round trip ----------------------------------------------------------

def test_fastq_round_trip(tmp_path):
    reads = make_run(5)
    path = tmp_path / "x.fastq"
    assert write_fastq(path, reads) == 5
    assert list(read_fastq(path)) == reads


def test_gzipped_fastq_round_trip(tmp_path):
    reads = make_run(3)
    path = tmp_path / "x.fastq.gz"
    write_fastq(path, reads)
    assert list(read_fastq(path)) == reads


def test_truncated_fastq_raises(tmp_path):
    path = tmp_path / "bad.fastq"
    path.write_text("@r1\nACGT\n+\n")
    with pytest.raises(ValueError):
        list(read_fastq(path))


def test_record_with_mismatched_lengths_raises(tmp_path):
    path = tmp_path / "bad.fastq"
    path.write_text("@r1\nACGT\n+\nII\n")
    with pytest.raises(ValueError):
        list(read_fastq(path))
