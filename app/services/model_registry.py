"""Carga y valida artefactos ML de entrenamiento offline (producción)."""
from __future__ import annotations

import json
from functools import lru_cache
from pathlib import Path
from typing import Any, Optional

import joblib
import numpy as np
import pandas as pd

from app.core.config import MODELS_DIR
from app.core.ml_features import FEATURE_COLS

PRODUCTION_DIR = MODELS_DIR / "production"


class ModelNotAvailableError(RuntimeError):
    """No hay artefacto válido para inferencia."""


def _version_path(version: Optional[str] = None) -> Path:
    root = PRODUCTION_DIR
    if version:
        return root / version
    current = root / "current_version.txt"
    if current.exists():
        ver = current.read_text(encoding="utf-8").strip()
        return root / ver
    # última carpeta v*
    versions = sorted([p for p in root.glob("v*") if p.is_dir()], reverse=True)
    if not versions:
        raise ModelNotAvailableError(
            "No hay modelos entrenados en data/models/production/. "
            "Ejecuta scripts/prepare_training_dataset.py y scripts/train_offline.py."
        )
    return versions[0]


def load_bundle(version: Optional[str] = None) -> dict[str, Any]:
    folder = _version_path(version)
    artifact = folder / "model_bundle.joblib"
    if not artifact.exists():
        raise ModelNotAvailableError(f"Falta artefacto: {artifact}")
    bundle = joblib.load(artifact)
    required = ("model", "features", "version", "threshold")
    missing = [k for k in required if k not in bundle]
    if missing:
        raise ModelNotAvailableError(f"Artefacto incompleto, faltan: {missing}")
    feats = list(bundle["features"])
    if feats != list(FEATURE_COLS):
        # Permitir subconjunto ordenado compatible
        if not all(f in FEATURE_COLS for f in feats):
            raise ModelNotAvailableError(
                f"Features del artefacto {feats} incompatibles con FEATURE_COLS={FEATURE_COLS}"
            )
    # smoke predict (DataFrame para respetar feature names del scaler)
    model = bundle["model"]
    scaler = bundle.get("scaler")
    dummy_df = pd.DataFrame(np.zeros((1, len(feats))), columns=feats)
    mat = scaler.transform(dummy_df) if scaler is not None else dummy_df.to_numpy(dtype=float)
    if not hasattr(model, "predict_proba"):
        raise ModelNotAvailableError("El modelo no expone predict_proba")
    _ = model.predict_proba(mat)
    return bundle


@lru_cache(maxsize=2)
def get_production_bundle(version: str = "") -> dict[str, Any]:
    return load_bundle(version or None)


def clear_bundle_cache() -> None:
    get_production_bundle.cache_clear()


def bundle_status() -> dict[str, Any]:
    try:
        bundle = load_bundle()
        return {
            "available": True,
            "version": bundle.get("version"),
            "model_name": bundle.get("model_name"),
            "threshold": bundle.get("threshold"),
            "features": bundle.get("features"),
            "trained_at": bundle.get("trained_at"),
            "metrics_summary": {
                k: {
                    "f1": v.get("f1"),
                    "average_precision": v.get("average_precision"),
                    "roc_auc": v.get("roc_auc"),
                }
                for k, v in (bundle.get("metrics") or {}).items()
                if isinstance(v, dict)
            },
            "label_provenance": bundle.get("label_provenance"),
        }
    except ModelNotAvailableError as exc:
        return {"available": False, "error": str(exc)}


def predict_proba_df(df: pd.DataFrame, bundle: Optional[dict] = None) -> tuple[np.ndarray, dict]:
    """Devuelve (proba, meta). No inventa probabilidades si falta el modelo."""
    bundle = bundle or load_bundle()
    feats = list(bundle["features"])
    X = df.copy()
    for col in feats:
        if col not in X.columns:
            X[col] = np.nan
        X[col] = pd.to_numeric(X[col], errors="coerce")
        # Imputación con 0 solo tras coerce; el scaler absorbe escala.
        # Mejor: usar mediana del train si estuviera guardada; por ahora 0 documentado.
        X[col] = X[col].fillna(0.0)
    mat_df = X[feats].astype(float)
    scaler = bundle.get("scaler")
    if scaler is not None:
        mat = scaler.transform(mat_df)
    else:
        mat = mat_df.to_numpy(dtype=float)
    proba = bundle["model"].predict_proba(mat)[:, 1]
    meta = {
        "version": bundle["version"],
        "threshold": float(bundle.get("threshold", 0.5)),
        "model_name": bundle.get("model_name"),
        "features": feats,
    }
    return proba, meta


def read_latest_metrics() -> Optional[dict]:
    path = PRODUCTION_DIR / "latest_metrics.json"
    if not path.exists():
        return None
    return json.loads(path.read_text(encoding="utf-8"))


def _as_float(value: Any) -> Optional[float]:
    if value is None:
        return None
    try:
        number = float(value)
    except (TypeError, ValueError):
        return None
    if number != number:
        return None
    return number


def production_eval_metrics(version: Optional[str] = None) -> dict[str, Any]:
    """Métricas de evaluación del modelo de producción (conjunto de prueba offline).

    El entrenamiento guarda `f1` y `average_precision`; la API y el PDF usan
    `f1_score` y `pr_auc`. Esta función normaliza ambos nombres.
    """
    doc = read_latest_metrics() or {}
    if version and doc.get("version") != version:
        folder = PRODUCTION_DIR / version / "metrics.json"
        if folder.exists():
            doc = json.loads(folder.read_text(encoding="utf-8"))
        else:
            doc = {}
    best = doc.get("best_model")
    block = (doc.get("metrics") or {}).get(best) if best else None
    if not isinstance(block, dict):
        try:
            bundle = load_bundle(version)
            best = bundle.get("model_name")
            block = (bundle.get("metrics") or {}).get(best) or {}
            doc = {"version": bundle.get("version"), "best_model": best}
        except ModelNotAvailableError:
            block = {}
    if not isinstance(block, dict):
        block = {}
    return {
        "version": doc.get("version"),
        "model_name": best,
        "accuracy": _as_float(block.get("accuracy")),
        "precision": _as_float(block.get("precision")),
        "recall": _as_float(block.get("recall")),
        "f1_score": _as_float(block.get("f1_score", block.get("f1"))),
        "roc_auc": _as_float(block.get("roc_auc")),
        "pr_auc": _as_float(block.get("pr_auc", block.get("average_precision"))),
        "threshold": _as_float(block.get("threshold", doc.get("threshold"))),
    }
