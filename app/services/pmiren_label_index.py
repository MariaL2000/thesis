"""Índice compacto de etiquetas científicas PmiREN (degradome) para enriquecer candidatos online.

No carga el dataset en PostgreSQL: lee interactions.csv.gz bajo demanda y cachea en memoria
un mapa (mirna_norm, gene_norm) → {label, label_source, scores}.
"""
from __future__ import annotations

import gzip
import re
from functools import lru_cache
from pathlib import Path
from typing import Optional

from app.core.config import LABEL_SOURCE_DEGRADOME, PMIREN_DATASET_DIR


def _norm_id(value: str) -> str:
    return re.sub(r"[^a-z0-9]+", "", (value or "").strip().lower())


def _gene_norm(target_or_gene: str) -> str:
    t = (target_or_gene or "").strip()
    if re.match(r"^AT[1-5MC]G\d+\.\d+$", t, re.I):
        t = t.rsplit(".", 1)[0]
    elif re.search(r"\.\d+$", t) and t.count(".") == 1:
        t = t.rsplit(".", 1)[0]
    return _norm_id(t)


@lru_cache(maxsize=1)
def load_degradome_label_index(
    dataset_dir: str = "",
    max_rows: int = 500_000,
) -> dict[tuple[str, str], dict]:
    root = Path(dataset_dir) if dataset_dir else PMIREN_DATASET_DIR
    path = root / "interactions.csv.gz"
    index: dict[tuple[str, str], dict] = {}
    if not path.exists():
        return index

    with gzip.open(path, "rt", encoding="utf-8", errors="replace") as fh:
        import csv

        reader = csv.DictReader(fh)
        n = 0
        for row in reader:
            n += 1
            if n > max_rows:
                break
            if (row.get("label_source") or "") != "degradome" and (row.get("label") or "") != "1":
                continue
            mir = _norm_id(row.get("mirna_id") or "")
            gene = _gene_norm(row.get("gene_id") or row.get("target_id") or "")
            if not mir or not gene:
                continue
            key = (mir, gene)
            # Conservar la primera (o la de mejor score si aparece)
            if key in index:
                continue
            index[key] = {
                "label": 1,
                "label_source": LABEL_SOURCE_DEGRADOME,
                "psrnatarget_score": row.get("psrnatarget_score") or None,
                "psrobot_score": row.get("psrobot_score") or None,
                "degradome_category": row.get("degradome_category") or None,
                "species": row.get("species") or None,
                "evidence_type": row.get("evidence_type") or "degradome",
            }
    return index


def lookup_pmiren_label(
    mirna_id: str,
    transcript_id: str,
    gene_id: Optional[str] = None,
) -> Optional[dict]:
    index = load_degradome_label_index()
    if not index:
        return None
    mir = _norm_id(mirna_id)
    candidates = []
    if gene_id:
        candidates.append(_gene_norm(gene_id))
    candidates.append(_gene_norm(transcript_id))
    for g in candidates:
        hit = index.get((mir, g))
        if hit:
            return hit
    return None


def clear_label_index_cache() -> None:
    load_degradome_label_index.cache_clear()
