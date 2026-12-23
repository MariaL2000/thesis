import gzip
import time
from pathlib import Path
from typing import List, Optional

import pandas as pd
from Bio import SeqIO
from Bio.Seq import Seq

from app.core.config import (
    LABEL_SOURCE_DEGRADOME,
    LABEL_SOURCE_SYNTHETIC_NEGATIVE,
    LABEL_SOURCE_UNLABELED,
    user_raw_dir,
)
from app.models.models import (
    IdentifiedMirna,
    InteractionCandidate,
    PipelineJobStatus,
    TranscriptomeReport,
)
from app.services.binding_affinity import score_binding
from app.services.database import SessionLocal
from app.services.disk_store import load_transcript_gene_map, parse_gene_id_from_header
from app.services.job_progress import set_job_progress
from app.services.pmiren_label_index import lookup_pmiren_label

# Límites para que el job termine en tiempo razonable (paso previo al ML)
MAX_MIRNAS_FOR_INTERACTION = 300
MAX_TRANSCRIPTS_SCAN = 80_000
PROGRESS_EVERY = 5_000


def _open_seq_file(path: Path):
    return gzip.open(path, "rt") if str(path).endswith(".gz") else open(path, "rt")


def _resolve_transcriptome_path(user_id: int, nombre_archivo: str, sequences_path: Optional[str]) -> Path:
    if sequences_path and Path(sequences_path).exists():
        return Path(sequences_path)
    candidate = user_raw_dir(user_id) / nombre_archivo
    if candidate.exists():
        return candidate
    fallback = Path("data/Secuencias") / nombre_archivo
    return fallback


def _seed_reverse_complement(seed: str) -> str:
    """El sitio en el mRNA es el complemento reverso del seed del miRNA."""
    return str(Seq(seed).reverse_complement())


def _resolve_label(mirna_id: str, transcript_id: str, gene_id: Optional[str]) -> tuple:
    """
    Etiqueta solo con evidencia científica (PmiREN degradome).
    Ausencia en el índice ≠ negativo.
    """
    hit = lookup_pmiren_label(mirna_id, transcript_id, gene_id)
    if hit:
        return 1, LABEL_SOURCE_DEGRADOME, hit
    return None, LABEL_SOURCE_UNLABELED, None


def calcular_caracteristicas_streaming(
    lista_mirnas: list,
    transcriptome_path: Path,
    max_pares_por_mirna: int = 5,
    max_transcripts_scan: int = MAX_TRANSCRIPTS_SCAN,
    gene_map: Optional[dict] = None,
    user_id: Optional[int] = None,
    job_tipo: Optional[str] = None,
) -> pd.DataFrame:
    """
    miRNAs en memoria (acotados).
    Transcriptoma en streaming; busca complemento reverso del seed en el mRNA.
    """
    gene_map = gene_map or {}
    mirna_ready = []
    for item in lista_mirnas:
        seq = (item.get("secuencia") or "").upper().replace("U", "T")
        if len(seq) < 8:
            continue
        seed = seq[1:8]
        mirna_ready.append(
            {
                "miRNA": item["miRNA"],
                "secuencia": seq,
                "seed": seed,
                "seed_rc": _seed_reverse_complement(seed),
                "read_count": item.get("read_count", 1),
                "match_type": item.get("match_type", ""),
            }
        )

    if not mirna_ready:
        return pd.DataFrame([])

    pares_por_mirna = {m["miRNA"]: 0 for m in mirna_ready}
    datos = []

    if not transcriptome_path.exists():
        raise ValueError(f"No se encontró transcriptoma en {transcriptome_path}")

    fmt = "fastq" if "fastq" in transcriptome_path.name.lower() else "fasta"
    scanned = 0
    t0 = time.time()

    with _open_seq_file(transcriptome_path) as handle:
        for record in SeqIO.parse(handle, fmt):
            scanned += 1
            if scanned > max_transcripts_scan:
                print(f"[interacciones] Límite de scan {max_transcripts_scan} transcritos alcanzado.")
                break

            if scanned % PROGRESS_EVERY == 0:
                if user_id and job_tipo:
                    set_job_progress(
                        user_id,
                        job_tipo,
                        min(95.0, 100.0 * scanned / max(max_transcripts_scan, 1)),
                        f"Transcritos revisados {scanned}",
                    )
                filled = sum(1 for v in pares_por_mirna.values() if v >= max_pares_por_mirna)
                print(
                    f"[interacciones] scan={scanned:,} pares={len(datos):,} "
                    f"mirnas_completos={filled}/{len(mirna_ready)} ({time.time()-t0:.1f}s)"
                )

            t_id = record.id.split()[0]
            t_seq = str(record.seq).upper().replace("U", "T")
            if len(t_seq) < 50:
                continue

            gene_id = gene_map.get(t_id) or parse_gene_id_from_header(record.description or t_id)
            # mrna_expression: solo si viniera en anotación tipo expr= / TPM=
            mrna_expr = _parse_expression_from_header(record.description or "")

            for m in mirna_ready:
                if pares_por_mirna[m["miRNA"]] >= max_pares_por_mirna:
                    continue
                seed_rc = m["seed_rc"]
                pos = t_seq.find(seed_rc)
                if pos < 0:
                    continue

                bio = score_binding(m["secuencia"], t_seq, seed_pos=pos)
                label, label_source, evidence = _resolve_label(m["miRNA"], t_id, gene_id)
                # Complementariedad/seed NO etiquetan solos como positivos
                datos.append(
                    _fila_interaccion(
                        m,
                        t_id,
                        bio,
                        label=label,
                        label_source=label_source,
                        gene_id=gene_id,
                        mrna_expression=mrna_expr,
                        evidence=evidence,
                    )
                )
                pares_por_mirna[m["miRNA"]] += 1

            if all(v >= max_pares_por_mirna for v in pares_por_mirna.values()):
                print(f"[interacciones] Todos los miRNA tienen {max_pares_por_mirna} pares (scan={scanned:,}).")
                break

    if datos:
        datos.extend(
            _synthetic_negatives(
                mirna_ready,
                transcriptome_path,
                n_per_mirna=2,
                max_scan=min(20_000, max_transcripts_scan),
                gene_map=gene_map,
            )
        )

    print(f"[interacciones] Fin: {len(datos)} filas en {time.time()-t0:.1f}s (scan={scanned:,})")
    return pd.DataFrame(datos)


def _parse_expression_from_header(header: str) -> Optional[float]:
    """Si el FASTA trae TPM=/FPKM=/expr=, úsalo; si no, None (no inventar 0)."""
    import re

    if not header:
        return None
    m = re.search(r"(?i)\b(?:tpm|fpkm|expr|expression)[=:]([0-9.+-eE]+)", header)
    if not m:
        return None
    try:
        return float(m.group(1))
    except ValueError:
        return None


def _synthetic_negatives(
    mirna_ready: list,
    transcriptome_path: Path,
    n_per_mirna: int = 2,
    max_scan: int = 20_000,
    gene_map: Optional[dict] = None,
) -> List[dict]:
    """Pares sin sitio (sin seed RC) → label=0 sintético documentado."""
    gene_map = gene_map or {}
    fmt = "fastq" if "fastq" in transcriptome_path.name.lower() else "fasta"
    out = []
    counts = {m["miRNA"]: 0 for m in mirna_ready}
    scanned = 0

    with _open_seq_file(transcriptome_path) as handle:
        for record in SeqIO.parse(handle, fmt):
            scanned += 1
            if scanned > max_scan:
                break
            t_id = record.id.split()[0]
            t_seq = str(record.seq).upper().replace("U", "T")
            if len(t_seq) < 50:
                continue
            gene_id = gene_map.get(t_id) or parse_gene_id_from_header(record.description or t_id)
            mrna_expr = _parse_expression_from_header(record.description or "")
            for m in mirna_ready:
                if counts[m["miRNA"]] >= n_per_mirna:
                    continue
                if m["seed_rc"] in t_seq:
                    continue
                # No marcar negativo si PmiREN dice que es degradome (conflicto)
                hit = lookup_pmiren_label(m["miRNA"], t_id, gene_id)
                if hit:
                    continue
                bio = score_binding(m["secuencia"], t_seq, seed_pos=None)
                bio["seed_match"] = 0
                bio["seed_position"] = None
                out.append(
                    _fila_interaccion(
                        m,
                        t_id,
                        bio,
                        label=0,
                        label_source=LABEL_SOURCE_SYNTHETIC_NEGATIVE,
                        gene_id=gene_id,
                        mrna_expression=mrna_expr,
                        evidence=None,
                    )
                )
                counts[m["miRNA"]] += 1
            if all(v >= n_per_mirna for v in counts.values()):
                break
    return out


def _fila_interaccion(
    mirna: dict,
    transcript_id: str,
    bio: dict,
    label,
    label_source: str,
    gene_id: Optional[str] = None,
    mrna_expression: Optional[float] = None,
    evidence: Optional[dict] = None,
) -> dict:
    row = {
        "mirna_id": mirna["miRNA"],
        "mrna_id": transcript_id,
        "gene_id": gene_id,
        "seed_match": int(bio.get("seed_match") or 0),
        "seed_position": bio.get("seed_position"),
        "match_length": bio.get("match_length"),
        "num_matches": bio.get("num_matches"),
        "mismatches": int(bio.get("mismatches") or 0),
        "gaps": int(bio.get("gaps") or 0),
        "indels": int(bio.get("indels") or 0),
        "complementarity": float(bio.get("complementarity") or 0.0),
        "alignment_score": bio.get("alignment_score"),
        "site_position": bio.get("site_position"),
        "site_length": bio.get("site_length"),
        "delta_g": bio.get("delta_g"),
        "accessibility": bio.get("accessibility"),
        "conservation": None,
        "mirna_expression": float(mirna["read_count"]) if mirna.get("read_count") is not None else None,
        "mrna_expression": mrna_expression,  # None si no hay dato de origen
        "label": label,
        "label_source": label_source,
        "psrnatarget_score": None,
        "psrobot_score": None,
        "degradome_category": None,
        "evidence": None,
    }
    if evidence:
        row["psrnatarget_score"] = _to_float_or_none(evidence.get("psrnatarget_score"))
        row["psrobot_score"] = _to_float_or_none(evidence.get("psrobot_score"))
        row["degradome_category"] = evidence.get("degradome_category")
        row["evidence"] = evidence.get("evidence_type") or LABEL_SOURCE_DEGRADOME
        if evidence.get("species"):
            row["species"] = evidence["species"]
    return row


def _to_float_or_none(v):
    if v is None or v == "":
        return None
    try:
        return float(v)
    except (TypeError, ValueError):
        return None


def _select_mirnas_for_interaction(mirnas_guardados: list, limit: int = MAX_MIRNAS_FOR_INTERACTION) -> list:
    """Prioriza exact > full_alignment > seed > novel y limita cantidad."""
    buckets = {"exact": [], "full_alignment": [], "seed": [], "ambiguous": [], "novel": []}
    for m in mirnas_guardados:
        item = {
            "miRNA": m.mirbase_id or m.mirna_id,
            "secuencia": m.mirna_sequence,
            "read_count": m.read_count or 1,
            "match_type": m.match_type or "",
        }
        mt = (m.match_type or "").lower()
        if mt in buckets:
            buckets[mt].append(item)
        else:
            buckets["novel"].append(item)

    for key in buckets:
        buckets[key].sort(key=lambda x: x["read_count"], reverse=True)

    selected = (
        buckets["exact"]
        + buckets["full_alignment"]
        + buckets["seed"]
        + buckets["ambiguous"]
        + buckets["novel"]
    )[:limit]
    print(
        f"[interacciones] miRNAs seleccionados: {len(selected)} "
        f"(exact={len(buckets['exact'])}, seed={len(buckets['seed'])}, "
        f"ambiguous={len(buckets['ambiguous'])}, novel={len(buckets['novel'])}, cap={limit})"
    )
    return selected


def procesar_interacciones_background(user_id: int, transcriptome_id: int, max_pares_por_mirna: int = 5):
    db = SessionLocal()
    job_nombre = f"Prediction Interaction - Run #{transcriptome_id}"
    job_status = None

    try:
        print(f"\nCálculo de interacciones user={user_id} transcriptome={transcriptome_id}")

        job_status = db.query(PipelineJobStatus).filter_by(user_id=user_id, tipo=job_nombre).first()
        if not job_status:
            job_status = PipelineJobStatus(
                user_id=user_id,
                archivo=f"transcriptome_{transcriptome_id}",
                tipo=job_nombre,
                estado="procesando",
            )
            db.add(job_status)
        else:
            job_status.estado = "procesando"
            job_status.detalle_error = None
        db.commit()

        transcriptome_record = (
            db.query(TranscriptomeReport).filter_by(user_id=user_id, id=transcriptome_id).first()
        )
        if not transcriptome_record:
            raise ValueError(f"No se encontró transcriptoma {transcriptome_id} para user {user_id}.")

        mirnas_guardados = db.query(IdentifiedMirna).filter_by(user_id=user_id).all()
        if not mirnas_guardados:
            raise ValueError(f"No hay miRNAs identificados para el usuario {user_id}.")

        lista_mirnas = _select_mirnas_for_interaction(mirnas_guardados)

        t_path = _resolve_transcriptome_path(
            user_id, transcriptome_record.archivo, transcriptome_record.sequences_path
        )
        print(f"[interacciones] Transcriptoma: {t_path} exists={t_path.exists()}")

        gene_map = {}
        if transcriptome_record.index_path:
            gene_map = load_transcript_gene_map(Path(transcriptome_record.index_path))
            print(f"[interacciones] gene_map size={len(gene_map)}")

        df = calcular_caracteristicas_streaming(
            lista_mirnas,
            t_path,
            max_pares_por_mirna,
            gene_map=gene_map,
            user_id=user_id,
            job_tipo=job_nombre,
        )

        db.query(InteractionCandidate).filter_by(
            user_id=user_id, transcriptome_id=transcriptome_id
        ).delete()
        db.commit()

        batch = []
        BATCH_SIZE = 2000
        n_rows = 0 if df is None or df.empty else len(df)

        if n_rows == 0:
            job_status.estado = "completado"
            job_status.validos_guardados = 0
            job_status.detalle_error = (
                "Sin pares con sitio (seed RC). Revisa transcriptoma y miRNAs identificados."
            )
            db.commit()
            print(f"[interacciones] 0 pares para user={user_id}")
            return

        for _, row in df.iterrows():
            batch.append(
                {
                    "user_id": user_id,
                    "transcriptome_id": transcriptome_id,
                    "mirna_id": row["mirna_id"],
                    "mrna_id": row["mrna_id"],
                    "gene_id": row.get("gene_id") if pd.notna(row.get("gene_id")) else None,
                    "species": row.get("species") if pd.notna(row.get("species")) else None,
                    "seed_match": int(row["seed_match"]),
                    "seed_position": int(row["seed_position"]) if pd.notna(row.get("seed_position")) else None,
                    "match_length": int(row["match_length"]) if pd.notna(row.get("match_length")) else None,
                    "num_matches": int(row["num_matches"]) if pd.notna(row.get("num_matches")) else None,
                    "mismatches": int(row["mismatches"]),
                    "gaps": int(row.get("gaps") or 0),
                    "indels": int(row.get("indels") or 0),
                    "complementarity": float(row["complementarity"]),
                    "alignment_score": float(row["alignment_score"]) if pd.notna(row.get("alignment_score")) else None,
                    "site_position": int(row["site_position"]) if pd.notna(row.get("site_position")) else None,
                    "site_length": int(row["site_length"]) if pd.notna(row.get("site_length")) else None,
                    "delta_g": float(row["delta_g"]) if pd.notna(row.get("delta_g")) else None,
                    "accessibility": float(row["accessibility"]) if pd.notna(row.get("accessibility")) else None,
                    "conservation": row.get("conservation") if pd.notna(row.get("conservation")) else None,
                    "mirna_expression": float(row["mirna_expression"]) if pd.notna(row.get("mirna_expression")) else None,
                    "mrna_expression": float(row["mrna_expression"]) if pd.notna(row.get("mrna_expression")) else None,
                    "psrnatarget_score": float(row["psrnatarget_score"]) if pd.notna(row.get("psrnatarget_score")) else None,
                    "psrobot_score": float(row["psrobot_score"]) if pd.notna(row.get("psrobot_score")) else None,
                    "degradome_category": str(row["degradome_category"]) if pd.notna(row.get("degradome_category")) else None,
                    "label": int(row["label"]) if pd.notna(row.get("label")) else None,
                    "label_source": row.get("label_source") or LABEL_SOURCE_UNLABELED,
                    "evidence": row.get("evidence") if pd.notna(row.get("evidence")) else None,
                }
            )
            if len(batch) >= BATCH_SIZE:
                db.bulk_insert_mappings(InteractionCandidate, batch)
                db.commit()
                batch = []
        if batch:
            db.bulk_insert_mappings(InteractionCandidate, batch)
            db.commit()

        job_status.estado = "completado"
        job_status.validos_guardados = n_rows
        job_status.detalle_error = None
        db.commit()
        print(f"Interacciones guardadas: {n_rows} (user={user_id})")

    except Exception as e:
        db.rollback()
        job_status = db.query(PipelineJobStatus).filter_by(user_id=user_id, tipo=job_nombre).first()
        if job_status:
            job_status.estado = "error"
            job_status.detalle_error = str(e)
            db.commit()
        print(f"Error interacciones user={user_id}: {e}")
    finally:
        db.close()
