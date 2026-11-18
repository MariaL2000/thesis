"""Pruebas de apareamiento, gene_id, labels y artefactos ML."""
from Bio.Seq import Seq

from app.core.ml_features import FEATURE_COLS
from app.services.binding_affinity import score_binding
from app.services.disk_store import parse_gene_id_from_header


def test_perfect_wc_site():
    mirna = "UGACAGAAGAGAGUGAGCAC"
    window = str(Seq(mirna.replace("U", "T")).reverse_complement())
    bio = score_binding(mirna, window, seed_pos=None)
    assert bio["mismatches"] == 0
    assert bio["indels"] == 0
    assert bio["complementarity"] >= 0.99
    assert bio["num_matches"] == bio["match_length"]


def test_wobble_not_indel():
    mirna = "UGACAGAAGAGAGUGAGCAC"
    rc = list(str(Seq(mirna.replace("U", "T")).reverse_complement()))
    i = rc.index("C")
    rc[i] = "T"  # wobble G-U
    bio = score_binding(mirna, "".join(rc), seed_pos=None)
    assert bio["wobble_pairs"] >= 1
    assert bio["indels"] == 0


def test_feature_cols_exclude_seed_match():
    assert "seed_match" not in FEATURE_COLS


def test_parse_gene_id_variants():
    assert parse_gene_id_from_header("AT1G01010.1 gene=AT1G01010") == "AT1G01010"
    assert parse_gene_id_from_header("transcript1 gene:LOC123") == "LOC123"
    assert parse_gene_id_from_header("x|gene|Os01g01010|desc") == "Os01g01010"
    assert parse_gene_id_from_header("AT2G18840.1") == "AT2G18840"


def test_production_bundle_if_present():
    import pandas as pd

    from app.services.model_registry import bundle_status, predict_proba_df

    status = bundle_status()
    if not status.get("available"):
        return
    df = pd.DataFrame(
        [
            {
                "complementarity": 0.8,
                "mismatches": 1,
                "delta_g": -22.0,
                "accessibility": 0.5,
                "match_length": 20,
                "num_matches": 18,
                "gaps": 0,
                "mirna_expression": 10.0,
            }
        ]
    )
    proba, meta = predict_proba_df(df)
    assert len(proba) == 1
    assert 0.0 <= float(proba[0]) <= 1.0
    assert meta.get("version")
