"""Actualiza el porcentaje de avance de un job en segundo plano."""
from __future__ import annotations

from app.models.models import PipelineJobStatus
from app.services.database import SessionLocal


def set_job_progress(
    user_id: int,
    tipo: str,
    pct: float,
    message: str,
    archivo: str | None = None,
    total_leidos: int | None = None,
) -> None:
    db = SessionLocal()
    try:
        query = db.query(PipelineJobStatus).filter_by(user_id=user_id, tipo=tipo)
        if archivo is not None:
            query = query.filter_by(archivo=archivo)
        job = query.order_by(PipelineJobStatus.id.desc()).first()
        if not job:
            return
        job.progress_pct = round(max(0.0, min(100.0, float(pct))), 1)
        job.progress_message = (message or "")[:255]
        if total_leidos is not None:
            job.total_leidos = int(total_leidos)
        if job.estado not in ("error", "completado"):
            job.estado = "procesando"
        db.commit()
    except Exception as exc:
        # Un aviso de avance no debe tumbar el procesamiento (SQLite ocupado).
        db.rollback()
        print(f"[progress] no se pudo actualizar {tipo}: {exc}")
    finally:
        db.close()
