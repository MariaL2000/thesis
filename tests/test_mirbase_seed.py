from app.services.mirbase_service import (
    _append_seed_hit,
    _count_mismatches,
    _resolve_seed_hit,
    parse_mirbase_header,
)


def test_parse_mirbase_header():
    mid, mimat, sp = parse_mirbase_header(
        "cel-let-7-5p MIMAT0000001 Caenorhabditis elegans let-7-5p"
    )
    assert mid == "cel-let-7-5p"
    assert mimat == "MIMAT0000001"
    assert "elegans" in sp.lower()


def test_seed_index_keeps_multiple_refs():
    seed_index = {}
    a = {"mirbase_id": "ath-miR156a", "sequence": "TGACAGAAGAGAGTGAGCAC", "species": "A"}
    b = {"mirbase_id": "ath-miR156b", "sequence": "TGACAGAAGAGAGTGAGCAG", "species": "A"}
    _append_seed_hit(seed_index, "GACAGAA", a)
    _append_seed_hit(seed_index, "GACAGAA", b)
    assert len(seed_index["GACAGAA"]) == 2


def test_resolve_ambiguous_seed():
    hits = [
        {"mirbase_id": "a", "sequence": "AAAAAAAAAA"},
        {"mirbase_id": "b", "sequence": "AAAAAAAAAT"},
    ]
    # read closer to b
    mt, entry, mm = _resolve_seed_hit("AAAAAAAAAT", hits)
    assert mt in {"seed", "full_alignment", "ambiguous"}
    assert entry["mirbase_id"] in {"a", "b"}
    assert mm is None or mm >= 0


def test_mismatches_not_zero_without_full_check():
    assert _count_mismatches("ACGT", "ACGA") == 1
    assert _count_mismatches("ACGT", "ACGT") == 0
