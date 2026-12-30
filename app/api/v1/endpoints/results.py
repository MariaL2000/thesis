"""Listados paginados, jobs y gráficos para el frontend. Solo lee datos reales."""
from __future__ import annotations

import csv
import io
from pathlib import Path
from typing import Optional

from fastapi import APIRouter, Depends, HTTPException, Query
from fastapi.responses import StreamingResponse
from sqlalchemy import or_
from sqlalchemy.orm import Session

from app.core.config import VISUALS_DIR
from app.models.models import (
    IdentifiedMirna,
    InteractionCandidate,
    PipelineJobStatus,
    TranscriptomeReport,
    User,
)
from app.services.database import get_db

router = APIRouter(tags=["Resultados para interfaz"])

PLOT_SUFFIXES = {".png", ".svg", ".jpg", ".jpeg", ".webp"}


def _require_user(db: Session, user_id: int) -> User:
    user = db.query(User).filter_by(id=user_id).first()
    if not user:
        raise HTTPException(status_code=404, detail=f"Usuario {user_id} no encontrado.")
    return user


def _latest_transcriptome(db: Session, user_id: int) -> TranscriptomeReport:
    transcriptome = (
        db.query(TranscriptomeReport)
        .filter_by(user_id=user_id)
        .order_by(TranscriptomeReport.id.desc())
        .first()
    )
    if not transcriptome:
        raise HTTPException(status_code=404, detail=f"No hay transcriptoma para el usuario {user_id}.")
    return transcriptome


@router.get("/jobs/{user_id}")
def listar_jobs(user_id: int, db: Session = Depends(get_db)):
    _require_user(db, user_id)
    jobs = (
        db.query(PipelineJobStatus)
        .filter_by(user_id=user_id)
        .order_by(PipelineJobStatus.id.desc())
        .all()
    )
    return {
        "user_id": user_id,
        "jobs": [
            {
                "id": job.id,
                "archivo": job.archivo,
                "tipo": job.tipo,
                "estado": job.estado,
                "total_leidos": job.total_leidos,
                "validos_guardados": job.validos_guardados,
                "descartados": job.descartados,
                "error": job.detalle_error,
                "progress_pct": job.progress_pct,
                "progress_message": job.progress_message,
            }
            for job in jobs
        ],
    }


def _mirna_query(db: Session, user_id: int, q: Optional[str], match_type: Optional[str]):
    query = db.query(IdentifiedMirna).filter(IdentifiedMirna.user_id == user_id)
    if match_type:
        query = query.filter(IdentifiedMirna.match_type == match_type)
    if q:
        like = f"%{q.strip()}%"
        query = query.filter(
            or_(
                IdentifiedMirna.mirna_id.ilike(like),
                IdentifiedMirna.mirbase_id.ilike(like),
                IdentifiedMirna.species.ilike(like),
                IdentifiedMirna.mirna_sequence.ilike(like),
            )
        )
    return query


def _mirna_row(item: IdentifiedMirna) -> dict:
    return {
        "id": item.id,
        "source_file": item.source_file,
        "mirna_id": item.mirna_id,
        "mirbase_id": item.mirbase_id,
        "sequence": item.mirna_sequence,
        "species": item.species,
        "read_count": item.read_count,
        "match_type": item.match_type,
        "mismatches": item.mismatches,
        "alignment_score": item.alignment_score,
    }


@router.get("/mirbase/resultados/{user_id}")
def listar_mirnas(
    user_id: int,
    q: Optional[str] = None,
    match_type: Optional[str] = None,
    limit: int = Query(50, ge=1, le=500),
    offset: int = Query(0, ge=0),
    db: Session = Depends(get_db),
):
    _require_user(db, user_id)
    query = _mirna_query(db, user_id, q, match_type)
    total = query.count()
    rows = query.order_by(IdentifiedMirna.read_count.desc(), IdentifiedMirna.id.asc()).offset(offset).limit(limit).all()
    return {
        "user_id": user_id,
        "total": total,
        "limit": limit,
        "offset": offset,
        "items": [_mirna_row(row) for row in rows],
    }


@router.get("/mirbase/resultados/{user_id}/csv")
def descargar_mirnas_csv(user_id: int, db: Session = Depends(get_db)):
    _require_user(db, user_id)
    rows = (
        db.query(IdentifiedMirna)
        .filter(IdentifiedMirna.user_id == user_id)
        .order_by(IdentifiedMirna.read_count.desc())
        .all()
    )
    buffer = io.StringIO()
    writer = csv.DictWriter(
        buffer,
        fieldnames=[
            "mirna_id",
            "mirbase_id",
            "sequence",
            "species",
            "read_count",
            "match_type",
            "mismatches",
            "alignment_score",
            "source_file",
        ],
    )
    writer.writeheader()
    for row in rows:
        payload = _mirna_row(row)
        payload.pop("id", None)
        writer.writerow(payload)
    buffer.seek(0)
    return StreamingResponse(
        iter([buffer.getvalue()]),
        media_type="text/csv",
        headers={"Content-Disposition": f'attachment; filename="mirnas_user_{user_id}.csv"'},
    )


def _interaction_query(
    db: Session,
    user_id: int,
    transcriptome_id: int,
    q: Optional[str],
    label_source: Optional[str],
    min_probability: Optional[float],
):
    query = db.query(InteractionCandidate).filter_by(user_id=user_id, transcriptome_id=transcriptome_id)
    if label_source:
        query = query.filter(InteractionCandidate.label_source == label_source)
    if min_probability is not None:
        query = query.filter(InteractionCandidate.ml_probability >= min_probability)
    if q:
        like = f"%{q.strip()}%"
        query = query.filter(
            or_(
                InteractionCandidate.mirna_id.ilike(like),
                InteractionCandidate.mrna_id.ilike(like),
                InteractionCandidate.gene_id.ilike(like),
            )
        )
    return query


def _interaction_row(item: InteractionCandidate) -> dict:
    return {
        "id": item.id,
        "mirna_id": item.mirna_id,
        "mrna_id": item.mrna_id,
        "gene_id": item.gene_id,
        "species": item.species,
        "seed_match": item.seed_match,
        "seed_position": item.seed_position,
        "match_length": item.match_length,
        "num_matches": item.num_matches,
        "mismatches": item.mismatches,
        "gaps": item.gaps,
        "complementarity": item.complementarity,
        "alignment_score": item.alignment_score,
        "delta_g": item.delta_g,
        "accessibility": item.accessibility,
        "mirna_expression": item.mirna_expression,
        "label": item.label,
        "label_source": item.label_source,
        "ml_probability": item.ml_probability,
        "evidence": item.evidence,
        "model_version": item.model_version,
        "degradome_category": item.degradome_category,
    }


@router.get("/interaction/resultados/{user_id}")
def listar_interacciones(
    user_id: int,
    q: Optional[str] = None,
    label_source: Optional[str] = None,
    min_probability: Optional[float] = Query(None, ge=0, le=1),
    limit: int = Query(50, ge=1, le=500),
    offset: int = Query(0, ge=0),
    db: Session = Depends(get_db),
):
    _require_user(db, user_id)
    transcriptome = _latest_transcriptome(db, user_id)
    query = _interaction_query(db, user_id, transcriptome.id, q, label_source, min_probability)
    total = query.count()
    rows = (
        query.order_by(InteractionCandidate.ml_probability.desc().nullslast(), InteractionCandidate.id.asc())
        .offset(offset)
        .limit(limit)
        .all()
    )
    return {
        "user_id": user_id,
        "transcriptome_id": transcriptome.id,
        "total": total,
        "limit": limit,
        "offset": offset,
        "items": [_interaction_row(row) for row in rows],
    }


@router.get("/interaction/resultados/{user_id}/csv")
def descargar_interacciones_csv(user_id: int, db: Session = Depends(get_db)):
    _require_user(db, user_id)
    transcriptome = _latest_transcriptome(db, user_id)
    rows = (
        db.query(InteractionCandidate)
        .filter_by(user_id=user_id, transcriptome_id=transcriptome.id)
        .order_by(InteractionCandidate.id.asc())
        .all()
    )
    fieldnames = list(_interaction_row(rows[0]).keys()) if rows else [
        "mirna_id",
        "mrna_id",
        "complementarity",
        "delta_g",
        "ml_probability",
        "label_source",
    ]
    buffer = io.StringIO()
    writer = csv.DictWriter(buffer, fieldnames=fieldnames)
    writer.writeheader()
    for row in rows:
        writer.writerow(_interaction_row(row))
    buffer.seek(0)
    return StreamingResponse(
        iter([buffer.getvalue()]),
        media_type="text/csv",
        headers={"Content-Disposition": f'attachment; filename="interacciones_user_{user_id}.csv"'},
    )


@router.get("/visuals/{user_id}")
def listar_graficos(user_id: int, db: Session = Depends(get_db)):
    _require_user(db, user_id)
    transcriptome = (
        db.query(TranscriptomeReport)
        .filter_by(user_id=user_id)
        .order_by(TranscriptomeReport.id.desc())
        .first()
    )
    if not transcriptome:
        return {"user_id": user_id, "transcriptome_id": None, "plots": []}

    folder = Path(VISUALS_DIR) / f"user_{user_id}_run_{transcriptome.id}"
    plots = []
    if folder.exists():
        for path in sorted(folder.iterdir()):
            if path.suffix.lower() not in PLOT_SUFFIXES:
                continue
            plots.append(
                {
                    "filename": path.name,
                    "url": f"/static/visuals/user_{user_id}_run_{transcriptome.id}/{path.name}",
                    "bytes": path.stat().st_size,
                }
            )
    return {
        "user_id": user_id,
        "transcriptome_id": transcriptome.id,
        "directory": str(folder),
        "plots": plots,
    }
