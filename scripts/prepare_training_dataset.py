#!/usr/bin/env python3
"""Prepara matriz de entrenamiento desde data/pmiren_dataset (streaming).

- Positivos: pares con label_source=degradome (+ features MFE de degradome_sites).
- Negativos: pares sintéticos intra-especie que NO aparecen como positivos
  (label_source=synthetic_negative). Documentado: no son controles de laboratorio.
- No carga el dataset completo en PostgreSQL.
- Escribe Parquet/CSV compacto + informe de validación.
"""
from __future__ import annotations

import argparse
import gzip
import json
import random
from collections import defaultdict
from pathlib import Path

import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
DEFAULT_DATA = ROOT / "data" / "pmiren_dataset" / "current"
DEFAULT_OUT = ROOT / "data" / "training"


def _f(x, default=None):
    try:
        if x is None or str(x).strip() == "":
            return default
        return float(x)
    except (TypeError, ValueError):
        return default


def _i(x, default=None):
    v = _f(x, None)
    if v is None:
        return default
    try:
        if v != v:  # NaN
            return default
        return int(v)
    except (TypeError, ValueError):
        return default


def resolve_dataset(path: Path) -> Path:
    path = path.expanduser().resolve()
    if (path / "interactions.csv.gz").exists():
        return path
    if (path / "current" / "interactions.csv.gz").exists():
        return path / "current"
    raise SystemExit(f"No se encontró interactions.csv.gz bajo {path}")


def load_expression_map(path: Path) -> dict[tuple[str, str], float]:
    """(species, mirna_id) → mean_rpm."""
    out: dict[tuple[str, str], float] = {}
    fp = path / "mirna_expression_summary.csv.gz"
    if not fp.exists():
        return out
    for chunk in pd.read_csv(fp, compression="gzip", dtype=str, chunksize=50_000):
        for _, r in chunk.iterrows():
            sp = (r.get("species") or "").strip()
            mid = (r.get("mirna_id") or "").strip()
            mean = _f(r.get("mean_rpm"), None)
            if sp and mid and mean is not None:
                out[(sp, mid)] = mean
    return out


def load_best_degradome_features(path: Path) -> dict[tuple[str, str, str], dict]:
    """(species, mirna, target) → mejores features MFE (menor p-value)."""
    best: dict[tuple[str, str, str], dict] = {}
    fp = path / "degradome_sites.csv.gz"
    if not fp.exists():
        return best
    for chunk in pd.read_csv(fp, compression="gzip", dtype=str, chunksize=80_000):
        for _, r in chunk.iterrows():
            key = (
                (r.get("species") or "").strip(),
                (r.get("mirna_id") or "").strip(),
                (r.get("target_id") or "").strip(),
            )
            if not all(key):
                continue
            p = _f(r.get("degradome_p_value"), 1.0)
            prev = best.get(key)
            if prev and prev["_p"] <= p:
                continue
            start = _i(r.get("site_start"), 0) or 0
            end = _i(r.get("site_end"), 0) or 0
            site_len = max(end - start + 1, 0) if end >= start else 0
            mfe_ratio = _f(r.get("mfe_ratio"), None)
            mfe_site = _f(r.get("mfe_site"), None)
            allen = _f(r.get("allen_score"), None)
            # Mapeo documentado → FEATURE_COLS online
            mismatches = 0
            if allen is not None:
                mismatches = max(0, min(int(round(allen / 2.0)), 12))
            match_length = site_len or 20
            num_matches = max(match_length - mismatches, 0)
            best[key] = {
                "_p": p,
                "complementarity": mfe_ratio if mfe_ratio is not None else 0.5,
                "mismatches": mismatches,
                "delta_g": mfe_site if mfe_site is not None else 0.0,
                "accessibility": None,  # no disponible en PmiREN degradome
                "match_length": match_length,
                "num_matches": num_matches,
                "gaps": 0,
                "degradome_category": (r.get("degradome_category") or "").strip(),
                "mfe_perfect": _f(r.get("mfe_perfect")),
                "mfe_ratio": mfe_ratio,
                "allen_score": allen,
            }
    return best


def _s(x) -> str:
    if x is None:
        return ""
    try:
        if pd.isna(x):
            return ""
    except Exception:
        pass
    return str(x).strip()


def _row_features_from_interaction(r, deg_feats: dict, expr: dict) -> dict:
    sp = _s(r.get("species"))
    mid = _s(r.get("mirna_id"))
    tid = _s(r.get("target_id"))
    key = (sp, mid, tid)
    feat = deg_feats.get(key, {})
    comp = feat.get("complementarity")
    if comp is None:
        ps = _f(r.get("psrnatarget_score"), None)
        pr = _f(r.get("psrobot_score"), None)
        score = ps if ps is not None else pr
        comp = max(0.25, min(0.95, 1.0 - (score or 2.5) / 5.0))
    alen = _i(r.get("alignment_length"), None) or int(feat.get("match_length") or 20)
    return {
        "species": sp,
        "mirna_id": mid,
        "target_id": tid,
        "gene_id": _s(r.get("gene_id")) or tid,
        "complementarity": float(comp),
        "mismatches": int(feat.get("mismatches") or 2),
        "delta_g": float(feat.get("delta_g") if feat.get("delta_g") is not None else -12.0),
        "accessibility": feat.get("accessibility"),
        "match_length": int(alen),
        "num_matches": int(feat.get("num_matches") or max(alen - 2, 0)),
        "gaps": int(feat.get("gaps") or 0),
        "mirna_expression": expr.get((sp, mid)),
        "degradome_category": _s(r.get("degradome_category")),
        "evidence_type": _s(r.get("evidence_type")),
        "_has_mfe": bool(feat),
    }


def stream_positives_and_background(
    path: Path,
    deg_feats: dict,
    expr: dict,
    max_pos: int,
    max_background: int,
    categories: set[str] | None,
) -> tuple[list[dict], list[dict], dict[str, set[tuple[str, str]]], dict]:
    """Positivos degradome + pool de features de predicciones sin degradome."""
    rows: list[dict] = []
    background: list[dict] = []
    pools: dict[str, set[tuple[str, str]]] = defaultdict(set)
    pos_pairs: dict[str, set[tuple[str, str]]] = defaultdict(set)
    stats = {
        "rows_seen": 0,
        "degradome_seen": 0,
        "positives_kept": 0,
        "with_mfe_features": 0,
        "skipped_category": 0,
        "background_kept": 0,
    }
    fp = path / "interactions.csv.gz"
    for chunk in pd.read_csv(fp, compression="gzip", dtype=str, chunksize=100_000):
        for _, r in chunk.iterrows():
            stats["rows_seen"] += 1
            sp = (r.get("species") or "").strip()
            mid = (r.get("mirna_id") or "").strip()
            tid = (r.get("target_id") or "").strip()
            if not (sp and mid and tid):
                continue
            pools[sp].add((mid, tid))
            is_deg = (r.get("label_source") or "") == "degradome" or (r.get("label") or "") == "1"
            feat_row = _row_features_from_interaction(r, deg_feats, expr)

            if is_deg:
                stats["degradome_seen"] += 1
                cat = feat_row["degradome_category"]
                if categories is not None and cat not in categories:
                    stats["skipped_category"] += 1
                    continue
                if feat_row["_has_mfe"]:
                    stats["with_mfe_features"] += 1
                if max_pos and len(rows) >= max_pos:
                    pass
                else:
                    row = {k: v for k, v in feat_row.items() if not k.startswith("_")}
                    row.update({"label": 1, "label_source": "degradome"})
                    rows.append(row)
                    pos_pairs[sp].add((mid, tid))
            else:
                # Pool de features reales (computational) para negativos no triviales
                if max_background and len(background) < max_background:
                    background.append(feat_row)

            if max_pos and len(rows) >= max_pos and len(background) >= max_background:
                break
        if max_pos and len(rows) >= max_pos and len(background) >= max_background:
            break
    stats["positives_kept"] = len(rows)
    stats["background_kept"] = len(background)
    return rows, background, pos_pairs, stats


def make_synthetic_negatives(
    pos_pairs: dict[str, set[tuple[str, str]]],
    pools: dict[str, set[tuple[str, str]]],
    background: list[dict],
    expr: dict,
    n_neg: int,
    rng: random.Random,
) -> list[dict]:
    """
    Negativos sintéticos no triviales:
    - IDs rewireados intra-especie (par ausente en positivos).
    - Features muestreadas del pool de predicciones reales sin degradome
      (misma magnitud que datos observados → evita AP=1 artificial).
    """
    mirnas_by_sp = {
        sp: sorted({m for m, _ in pairs}) for sp, pairs in pools.items() if pairs
    }
    targets_by_sp = {
        sp: sorted({t for _, t in pairs}) for sp, pairs in pools.items() if pairs
    }
    species_list = [sp for sp in mirnas_by_sp if len(mirnas_by_sp[sp]) >= 2 and len(targets_by_sp[sp]) >= 2]
    if not species_list or not background:
        return []

    out: list[dict] = []
    attempts = 0
    max_attempts = n_neg * 50
    while len(out) < n_neg and attempts < max_attempts:
        attempts += 1
        sp = rng.choice(species_list)
        mid = rng.choice(mirnas_by_sp[sp])
        tid = rng.choice(targets_by_sp[sp])
        if (mid, tid) in pos_pairs.get(sp, set()):
            continue
        src = rng.choice(background)
        out.append(
            {
                "species": sp,
                "mirna_id": mid,
                "target_id": tid,
                "gene_id": tid.split(".")[0] if "." in tid else tid,
                "complementarity": float(src["complementarity"]),
                "mismatches": int(src["mismatches"]),
                "delta_g": float(src["delta_g"]),
                "accessibility": src.get("accessibility"),
                "match_length": int(src["match_length"]),
                "num_matches": int(src["num_matches"]),
                "gaps": int(src["gaps"]),
                "mirna_expression": expr.get((sp, mid), src.get("mirna_expression")),
                "label": 0,
                "label_source": "synthetic_negative",
                "degradome_category": "",
                "evidence_type": "synthetic_rewire_features_from_unlabeled_predictions",
            }
        )
    return out


def collect_pools_quick(path: Path, max_rows: int = 400_000) -> dict[str, set[tuple[str, str]]]:
    pools: dict[str, set[tuple[str, str]]] = defaultdict(set)
    n = 0
    fp = path / "interactions.csv.gz"
    for chunk in pd.read_csv(
        fp,
        compression="gzip",
        dtype=str,
        chunksize=100_000,
        usecols=["species", "mirna_id", "target_id"],
    ):
        for _, r in chunk.iterrows():
            sp, mid, tid = r["species"], r["mirna_id"], r["target_id"]
            if sp and mid and tid:
                pools[sp].add((mid, tid))
            n += 1
            if n >= max_rows:
                return pools
    return pools


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--dataset", type=Path, default=DEFAULT_DATA)
    ap.add_argument("--output", type=Path, default=DEFAULT_OUT)
    ap.add_argument("--max-positives", type=int, default=40_000)
    ap.add_argument("--neg-ratio", type=float, default=1.0, help="Negativos / positivos")
    ap.add_argument(
        "--degradome-categories",
        default="0,1,2,3,4",
        help="Categorías CleaveLand a aceptar como positivo (0=mejor).",
    )
    ap.add_argument("--seed", type=int, default=42)
    args = ap.parse_args()

    data = resolve_dataset(args.dataset)
    out = args.output.expanduser().resolve()
    out.mkdir(parents=True, exist_ok=True)
    cats = {c.strip() for c in args.degradome_categories.split(",") if c.strip()}

    print(f"Dataset: {data}")
    print("Cargando expresión agregada...")
    expr = load_expression_map(data)
    print(f"  expression keys={len(expr)}")
    print("Cargando features degradome (mejor p-value por par)...")
    deg = load_best_degradome_features(data)
    print(f"  degradome feature keys={len(deg)}")

    print("Extrayendo positivos + pool de features unlabeled...")
    max_bg = max(args.max_positives * 3, 20_000)
    positives, background, pos_pairs, stats = stream_positives_and_background(
        data, deg, expr, args.max_positives, max_bg, cats
    )
    print(f"  positives={len(positives)} background_features={len(background)} | stats={stats}")

    print("Construyendo pool de IDs para rewire...")
    pools = collect_pools_quick(data)
    n_neg = int(len(positives) * args.neg_ratio)
    rng = random.Random(args.seed)
    negatives = make_synthetic_negatives(pos_pairs, pools, background, expr, n_neg, rng)
    print(f"  negatives={len(negatives)}")

    df = pd.DataFrame(positives + negatives)
    if df.empty:
        raise SystemExit("No se generaron filas de entrenamiento.")

    # Imputación mínima solo para columnas numéricas de X (mediana de train se guarda aparte)
    for col in ("accessibility", "mirna_expression"):
        if col in df.columns:
            med = pd.to_numeric(df[col], errors="coerce").median()
            df[col] = pd.to_numeric(df[col], errors="coerce").fillna(med if pd.notna(med) else 0.0)

    train_path = out / "training_matrix.parquet"
    csv_path = out / "training_matrix.csv.gz"
    df.to_parquet(train_path, index=False)
    df.to_csv(csv_path, index=False, compression="gzip")

    report = {
        "dataset_root": str(data),
        "rows_total": int(len(df)),
        "positives": int((df["label"] == 1).sum()),
        "negatives_synthetic": int((df["label"] == 0).sum()),
        "label_sources": df["label_source"].value_counts().to_dict(),
        "species_n": int(df["species"].nunique()),
        "positives_stats": stats,
        "methodology": {
            "positive_source": "PmiREN degradome (CleaveLand / Target_gene_info.Degradome)",
            "negative_source": (
                "synthetic_rewire_within_species + feature vectors sampled from "
                "unlabeled computational predictions (NOT laboratory-validated)"
            ),
            "miRTarBase": "not used (plant coverage insufficient); reserved for future animal/plant merges",
            "feature_mapping": {
                "complementarity": "mfe_ratio from CleaveLand (or psRNAtarget-mapped fallback)",
                "delta_g": "mfe_site (kcal/mol estimate from CleaveLand, not wet-lab ΔG)",
                "mismatches": "derived from allen_score/2 clipped",
                "seed_match": "EXCLUDED from X to avoid leakage",
            },
            "warnings": [
                "Synthetic negatives enable supervised training but are not true biological non-interactions.",
                "Features for negatives come from real unlabeled predictions to avoid trivially separable AP≈1.",
                "Consider PU-learning in a later iteration if validated negatives become available.",
                "AP/ROC near 1.0 must be inspected for leakage and class-conditional feature shift.",
            ],
        },
        "outputs": {"parquet": str(train_path), "csv_gz": str(csv_path)},
    }
    report_path = out / "dataset_validation_report.json"
    report_path.write_text(json.dumps(report, ensure_ascii=False, indent=2), encoding="utf-8")
    print(json.dumps(report, ensure_ascii=False, indent=2))
    print(f"OK → {train_path}")


if __name__ == "__main__":
    main()
