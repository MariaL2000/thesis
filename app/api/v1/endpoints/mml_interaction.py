from fastapi import APIRouter, BackgroundTasks, Depends, HTTPException
from sqlalchemy.orm import Session

from app.models.models import MLModelRun, TranscriptomeReport, User
from app.services.database import get_db
from app.services.mml_service import predecir_con_modelo_produccion_background
from app.services.model_registry import bundle_status, production_eval_metrics, read_latest_metrics

router = APIRouter(prefix="/ml", tags=["Machine Learning"])


@router.get("/modelo-status")
def estado_modelo_produccion():
    """Comprueba si existe un artefacto offline válido para inferencia."""
    status = bundle_status()
    latest = read_latest_metrics()
    return {
        "status": "disponible" if status.get("available") else "no_disponible",
        **status,
        "latest_metrics_file": latest,
        "entrenamiento_offline": {
            "prepare": "python scripts/prepare_training_dataset.py",
            "train": "python scripts/train_offline.py",
        },
    }


@router.post("/entrenar-interacciones/{user_id}")
@router.post("/predecir-interacciones/{user_id}")
async def iniciar_inferencia_ml(
    user_id: int,
    background_tasks: BackgroundTasks,
    db: Session = Depends(get_db),
):
    """
    Inferencia con el modelo de producción (entrenado offline).
    No reentrena ni usa etiquetas proxy. El path /entrenar-interacciones
    se conserva por compatibilidad con clientes existentes.
    """
    try:
        user = db.query(User).filter_by(id=user_id).first()
        if not user:
            raise HTTPException(status_code=404, detail=f"El usuario con ID {user_id} no está registrado.")

        status = bundle_status()
        if not status.get("available"):
            raise HTTPException(
                status_code=503,
                detail={
                    "error": "modelo_no_disponible",
                    "mensaje": status.get("error"),
                    "hint": "Entrena offline con scripts/prepare_training_dataset.py y scripts/train_offline.py",
                },
            )

        transcriptome = (
            db.query(TranscriptomeReport)
            .filter_by(user_id=user_id)
            .order_by(TranscriptomeReport.id.desc())
            .first()
        )
        if not transcriptome:
            raise HTTPException(
                status_code=404,
                detail=f"No se encontró transcriptoma para el usuario {user_id}.",
            )

        background_tasks.add_task(
            predecir_con_modelo_produccion_background, user_id, transcriptome.id
        )

        return {
            "status": "procesando",
            "mode": "inference_only",
            "user_id": user_id,
            "transcriptome_id": transcriptome.id,
            "model_version": status.get("version"),
            "message": (
                f"Inferencia ML iniciada para usuario {user_id} "
                f"con modelo {status.get('version')} (sin reentrenar)."
            ),
            "metrics_get": f"/api/v1/ml/metricas/{user_id}",
            "model_status_get": "/api/v1/ml/modelo-status",
        }

    except HTTPException:
        raise
    except Exception as e:
        raise HTTPException(status_code=500, detail=f"Error al iniciar inferencia ML: {str(e)}")


@router.get("/metricas/{user_id}")
def obtener_metricas_ml(user_id: int, db: Session = Depends(get_db)):
    """GET de métricas / runs (inferencia online + métricas offline si existen)."""
    runs = (
        db.query(MLModelRun)
        .filter_by(user_id=user_id)
        .order_by(MLModelRun.trained_at.desc())
        .limit(20)
        .all()
    )
    offline = read_latest_metrics()
    if not runs and not offline:
        return {
            "status": "pendiente",
            "user_id": user_id,
            "mensaje": "Aún no hay corridas de ML ni artefactos offline.",
            "runs": [],
            "offline_training": None,
        }

    def _run_metrics(run: MLModelRun) -> dict:
        accuracy = run.accuracy
        precision = run.precision
        recall = run.recall
        f1_score = run.f1_score
        roc_auc = run.roc_auc
        pr_auc = run.pr_auc
        if accuracy is None or f1_score is None:
            offline_eval = production_eval_metrics(run.model_version)
            accuracy = offline_eval.get("accuracy")
            precision = offline_eval.get("precision")
            recall = offline_eval.get("recall")
            f1_score = offline_eval.get("f1_score")
            roc_auc = offline_eval.get("roc_auc")
            pr_auc = offline_eval.get("pr_auc")
        return {
            "model_version": run.model_version,
            "model_name": run.model_name,
            "transcriptome_id": run.transcriptome_id,
            "training_dataset": run.training_dataset,
            "features_used": run.features_used,
            "accuracy": accuracy,
            "precision": precision,
            "recall": recall,
            "f1_score": f1_score,
            "roc_auc": roc_auc,
            "pr_auc": pr_auc,
            "trained_at": run.trained_at,
            "plots_dir": run.plots_dir,
            "mode": "inference" if (run.training_dataset or "").startswith("offline_") else "legacy",
        }

    return {
        "status": "completado" if runs or offline else "pendiente",
        "user_id": user_id,
        "offline_training": offline,
        "runs": [_run_metrics(r) for r in runs],
    }
