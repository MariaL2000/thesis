"""Inferencia ML online con artefactos entrenados offline.

El entrenamiento completo YA NO corre aquí ni usa etiquetas proxy seed_match.
Ver: scripts/prepare_training_dataset.py y scripts/train_offline.py.
"""
from __future__ import annotations

import json
from datetime import datetime, timezone

import pandas as pd

from app.core.config import VISUALS_DIR
from app.core.ml_features import FEATURE_COLS
from app.models.models import InteractionCandidate, MLModelRun, PipelineJobStatus
from app.services.database import SessionLocal
from app.services.model_registry import (
    ModelNotAvailableError,
    bundle_status,
    predict_proba_df,
    production_eval_metrics,
)
from app.services.plots_service import generar_graficos_inferencia


def predecir_con_modelo_produccion_background(user_id: int, transcriptome_id: int):
    """Carga el modelo de producción y anota ml_probability en candidatos del usuario."""
    db = SessionLocal()
    job_nombre = f"Machine Learning Prediction - Run #{transcriptome_id}"
    job_status = None
    try:
        print(f"\n[ML-infer] user={user_id} transcriptome={transcriptome_id}")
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

        status = bundle_status()
        if not status.get("available"):
            raise ModelNotAvailableError(status.get("error") or "Modelo no disponible")

        rows = (
            db.query(InteractionCandidate)
            .filter_by(user_id=user_id, transcriptome_id=transcriptome_id)
            .all()
        )
        if not rows:
            raise ValueError("No hay interacciones candidatas para puntuar.")

        records = []
        for r in rows:
            records.append(
                {
                    "id": r.id,
                    "mirna_id": r.mirna_id,
                    "mrna_id": r.mrna_id,
                    "complementarity": r.complementarity,
                    "mismatches": r.mismatches,
                    "delta_g": r.delta_g,
                    "accessibility": r.accessibility,
                    "match_length": r.match_length,
                    "num_matches": r.num_matches,
                    "gaps": r.gaps,
                    "mirna_expression": r.mirna_expression,
                    "seed_match": r.seed_match,
                    "label": r.label,
                    "label_source": r.label_source,
                    "ml_probability": r.ml_probability,
                }
            )
        df = pd.DataFrame(records)
        proba, meta = predict_proba_df(df)
        thr = float(meta["threshold"])
        version = meta["version"]

        for i, r in enumerate(rows):
            r.ml_probability = float(proba[i])
            r.model_version = version
        db.commit()

        # Métricas del entrenamiento offline (test held-out). La inferencia no las recalcula:
        # el análisis del usuario no trae etiquetas degradome.
        eval_metrics = production_eval_metrics(version)
        if eval_metrics.get("accuracy") is None or eval_metrics.get("f1_score") is None:
            raise ModelNotAvailableError(
                f"El artefacto {version} no tiene métricas de evaluación "
                "(accuracy/f1). Vuelve a ejecutar scripts/train_offline.py."
            )

        # Registrar corrida de inferencia (no entrenamiento)
        run = MLModelRun(
            user_id=user_id,
            transcriptome_id=transcriptome_id,
            model_version=version,
            model_name=meta.get("model_name") or eval_metrics.get("model_name") or "production",
            training_dataset="offline_pmiren_production_artifact",
            features_used=json.dumps(meta.get("features") or FEATURE_COLS),
            hyperparameters=json.dumps(
                {
                    "mode": "inference_only",
                    "threshold": thr,
                    "label_provenance": status.get("label_provenance"),
                    "metrics_source": "offline_test_set",
                }
            ),
            accuracy=eval_metrics["accuracy"],
            precision=eval_metrics["precision"],
            recall=eval_metrics["recall"],
            f1_score=eval_metrics["f1_score"],
            roc_auc=eval_metrics["roc_auc"],
            pr_auc=eval_metrics["pr_auc"],
            plots_dir=str(VISUALS_DIR / f"user_{user_id}_run_{transcriptome_id}"),
            artifact_path=str(
                (status.get("version") and f"data/models/production/{version}/model_bundle.joblib")
                or ""
            ),
            trained_at=datetime.now(timezone.utc),
        )
        db.add(run)
        db.commit()

        df["ml_probability"] = proba
        generar_graficos_inferencia(user_id, transcriptome_id, df, threshold=thr)

        job_status.estado = "completado"
        db.commit()
        print(
            f"[ML-infer] OK version={version} n={len(rows)} "
            f"proba_mean={float(proba.mean()):.3f} thr={thr:.3f}"
        )
    except Exception as e:
        db.rollback()
        job_status = db.query(PipelineJobStatus).filter_by(user_id=user_id, tipo=job_nombre).first()
        if job_status:
            job_status.estado = "error"
            job_status.detalle_error = str(e)
            db.commit()
        print(f"[ML-infer Error] {e}")
    finally:
        db.close()


# Alias de compatibilidad: el endpoint antiguo llamaba a entrenar_*; ahora solo infiere.
entrenar_comparar_modelos_ml_background = predecir_con_modelo_produccion_background
