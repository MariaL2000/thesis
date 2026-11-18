"""
Persistencia en disco de secuencias/colapsados/índices.
La DB solo guarda rutas y metadatos.
"""
from __future__ import annotations

import csv
from pathlib import Path
from typing import Dict, Iterable, Iterator, Optional, Tuple

from app.core.config import user_processed_dir


COLLAPSED_HEADER = ["sequence", "read_count", "representative_id"]
TRANSCRIPT_INDEX_HEADER = ["transcript_id", "gene_id", "length_bp", "file_offset", "annotation"]


def collapsed_reads_path(user_id: int, source_filename: str) -> Path:
    safe = Path(source_filename).stem.replace(" ", "_")
    return user_processed_dir(user_id) / f"collapsed_{safe}.tsv"


def transcript_index_path(user_id: int, source_filename: str) -> Path:
    safe = Path(source_filename).stem.replace(" ", "_")
    return user_processed_dir(user_id) / f"transcript_index_{safe}.tsv"


def write_collapsed_reads(
    path: Path,
    collapsed: Dict[str, Dict],
) -> int:
    """
    Escribe seq → {read_count, representative_id}.
    Retorna número de secuencias únicas.
    """
    path.parent.mkdir(parents=True, exist_ok=True)
    with open(path, "w", newline="", encoding="utf-8") as fh:
        writer = csv.DictWriter(fh, fieldnames=COLLAPSED_HEADER, delimiter="\t")
        writer.writeheader()
        for seq, info in collapsed.items():
            writer.writerow(
                {
                    "sequence": seq,
                    "read_count": info["read_count"],
                    "representative_id": info.get("representative_id", ""),
                }
            )
    return len(collapsed)


def iter_collapsed_reads(path: Path) -> Iterator[Tuple[str, int, str]]:
    """Streaming: (sequence, read_count, representative_id)."""
    if not path.exists():
        yield from ()
        return
    with open(path, "r", encoding="utf-8") as fh:
        reader = csv.DictReader(fh, delimiter="\t")
        for row in reader:
            yield (
                row["sequence"],
                int(row["read_count"]),
                row.get("representative_id") or "",
            )


def write_transcript_index(
    path: Path,
    rows: Iterable[dict],
) -> int:
    path.parent.mkdir(parents=True, exist_ok=True)
    count = 0
    with open(path, "w", newline="", encoding="utf-8") as fh:
        writer = csv.DictWriter(fh, fieldnames=TRANSCRIPT_INDEX_HEADER, delimiter="\t")
        writer.writeheader()
        for row in rows:
            writer.writerow(
                {
                    "transcript_id": row["transcript_id"],
                    "gene_id": row.get("gene_id") or "",
                    "length_bp": row["length_bp"],
                    "file_offset": row.get("file_offset") if row.get("file_offset") is not None else "",
                    "annotation": row.get("annotation") or "",
                }
            )
            count += 1
    return count


def parse_gene_id_from_header(header: str) -> Optional[str]:
    """
    Extrae gene_id de cabeceras FASTA comunes:
    - gene=AT1G01010 / gene:AT1G01010 / gene_id=...
    - locus=... / parent=...
    - Ath|gene|AT1G01010|...
    - segundo token si parece ID biológico
    - si el transcript es AT1G01010.1 → AT1G01010
    """
    import re

    if not header:
        return None
    text = header.strip()
    # Patrones clave=valor
    for pat in (
        r"(?i)\bgene(?:_id)?[=:]([A-Za-z0-9._-]+)",
        r"(?i)\blocus[=:]([A-Za-z0-9._-]+)",
        r"(?i)\bparent[=:]([A-Za-z0-9._-]+)",
        r"(?i)\bgene_symbol[=:]([A-Za-z0-9._-]+)",
    ):
        m = re.search(pat, text)
        if m:
            return m.group(1)

    # Tokens separados por | (Ensembl / Phytozome / NCBI-ish)
    pipe_parts = [p for p in text.split("|") if p.strip()]
    for i, p in enumerate(pipe_parts):
        if p.lower() in {"gene", "geneid", "locus"} and i + 1 < len(pipe_parts):
            return pipe_parts[i + 1].split()[0]

    tid = text.split()[0] if text.split() else ""
    # Isoforma → gen (AT1G01010.1, Os01t... .1)
    if re.match(r"^AT[1-5MC]G\d+\.\d+$", tid, re.I):
        return tid.rsplit(".", 1)[0]
    if re.search(r"\.\d+$", tid) and tid.count(".") == 1 and len(tid) <= 40:
        return tid.rsplit(".", 1)[0]

    parts = text.replace("|", " ").split()
    if len(parts) >= 2 and not parts[1].startswith("(") and len(parts[1]) <= 64:
        return parts[1]
    return None


def load_transcript_gene_map(index_path: Path) -> dict[str, str]:
    """transcript_id → gene_id desde el índice en disco."""
    out: dict[str, str] = {}
    if not index_path or not Path(index_path).exists():
        return out
    with open(index_path, "r", encoding="utf-8") as fh:
        reader = csv.DictReader(fh, delimiter="\t")
        for row in reader:
            tid = (row.get("transcript_id") or "").strip()
            gid = (row.get("gene_id") or "").strip()
            if tid and gid:
                out[tid] = gid
    return out
