from app.services.adapter_trim import (
    load_adapter_sequence,
    trim_3prime_adapter,
    trim_and_filter,
    TrimStats,
)

ADAPTER_ILLUMINA_SMALLRNA_3P = load_adapter_sequence()


def test_exact_adapter_trim():
    insert = "ACGTACGTACGTACGTAC"  # 18 nt
    seq = insert + ADAPTER_ILLUMINA_SMALLRNA_3P
    trimmed, detected, backend = trim_3prime_adapter(seq)
    assert detected is True
    assert trimmed == insert
    assert backend in {"cutadapt", "fallback"}


def test_partial_adapter_at_end():
    insert = "ACGTACGTACGTACGTAC"
    partial = ADAPTER_ILLUMINA_SMALLRNA_3P[:10]
    seq = insert + partial
    trimmed, detected, _ = trim_3prime_adapter(seq, min_overlap=6)
    assert detected is True
    assert trimmed == insert


def test_mismatch_tolerance():
    insert = "ACGTACGTACGTACGTAC"
    ada = list(ADAPTER_ILLUMINA_SMALLRNA_3P)
    ada[2] = "C" if ada[2] != "C" else "A"  # 1 mismatch
    seq = insert + "".join(ada)
    trimmed, detected, _ = trim_3prime_adapter(seq, max_error_rate=0.1, min_overlap=10)
    assert detected is True
    assert len(trimmed) == len(insert)


def test_length_filter_stats():
    stats = TrimStats()
    short = "ACGT" + ADAPTER_ILLUMINA_SMALLRNA_3P
    cleaned, info = trim_and_filter(short, min_len=16, max_len=30, stats=stats)
    assert cleaned is None
    assert info["discard_reason"] == "too_short"
    assert stats.discarded_too_short == 1

    ok = "ACGTACGTACGTACGTAC" + ADAPTER_ILLUMINA_SMALLRNA_3P
    cleaned2, info2 = trim_and_filter(ok, min_len=16, max_len=30, stats=stats)
    assert cleaned2 == "ACGTACGTACGTACGTAC"
    assert stats.passed_qc == 1
    assert "sequence_original" in info2
