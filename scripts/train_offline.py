#!/usr/bin/env python3
"""Entrena modelos fuera de producción y escribe artefactos versionados.

- NO usa seed_match en X.
- Split por grupo (mirna_id) para reducir fuga de pares relacionados.
- Si no hay ambas clases con evidencia mínima, ABORTA (no proxy silencioso).
- Artefactos en data/models/production/<version>/
"""
from __future__ import annotations

import argparse
import json
import sys
from datetime import datetime, timezone
from pathlib import Path

import joblib
import numpy as np
import pandas as pd
from sklearn.ensemble import RandomForestClassifier
from sklearn.linear_model import LogisticRegression
from sklearn.metrics import (
    accuracy_score,
    average_precision_score,
    confusion_matrix,
    f1_score,
    precision_recall_curve,
    precision_score,
    recall_score,
    roc_auc_score,
)
from sklearn.model_selection import GroupShuffleSplit
from sklearn.preprocessing import StandardScaler

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))

from app.core.ml_features import FEATURE_COLS  # noqa: E402

DEFAULT_MATRIX = ROOT / "data" / "training" / "training_matrix.parquet"
DEFAULT_OUT = ROOT / "data" / "models" / "production"


def _metrics(y_true, y_pred, y_proba) -> dict:
    out = {
        "accuracy": float(accuracy_score(y_true, y_pred)),
        "precision": float(precision_score(y_true, y_pred, zero_division=0)),
        "recall": float(recall_score(y_true, y_pred, zero_division=0)),
        "f1": float(f1_score(y_true, y_pred, zero_division=0)),
        "sensitivity": float(recall_score(y_true, y_pred, zero_division=0)),
    }
    cm = confusion_matrix(y_true, y_pred, labels=[0, 1])
    tn, fp, fn, tp = cm.ravel()
    out["specificity"] = float(tn / (tn + fp)) if (tn + fp) else 0.0
    out["confusion_matrix"] = {"tn": int(tn), "fp": int(fp), "fn": int(fn), "tp": int(tp)}
    if len(np.unique(y_true)) > 1:
        out["roc_auc"] = float(roc_auc_score(y_true, y_proba))
        out["average_precision"] = float(average_precision_score(y_true, y_proba))
    return out


def choose_threshold(y_true, y_proba) -> float:
    """Umbral por máximo F1 en el conjunto de validación."""
    precision, recall, thresholds = precision_recall_curve(y_true, y_proba)
    if len(thresholds) == 0:
        return 0.5
    f1s = 2 * precision[:-1] * recall[:-1] / np.clip(precision[:-1] + recall[:-1], 1e-9, None)
    return float(thresholds[int(np.nanargmax(f1s))])


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--matrix", type=Path, default=DEFAULT_MATRIX)
    ap.add_argument("--output", type=Path, default=DEFAULT_OUT)
    ap.add_argument("--min-positives", type=int, default=50)
    ap.add_argument("--min-negatives", type=int, default=50)
    args = ap.parse_args()

    matrix = args.matrix.expanduser().resolve()
    if not matrix.exists():
        # fallback CSV
        alt = matrix.with_suffix("").with_suffix(".csv.gz")
        if alt.exists():
            matrix = alt
        else:
            raise SystemExit(
                f"No existe matriz {args.matrix}. Ejecuta antes:\n"
                f"  python scripts/prepare_training_dataset.py"
            )

    print(f"Leyendo {matrix} ...")
    if matrix.suffix == ".parquet":
        df = pd.read_parquet(matrix)
    else:
        df = pd.read_csv(matrix, compression="gzip")

    labeled = df[df["label"].isin([0, 1])].copy()
    n_pos = int((labeled["label"] == 1).sum())
    n_neg = int((labeled["label"] == 0).sum())
    sources = labeled["label_source"].value_counts().to_dict()
    print(f"Filas={len(labeled)} pos={n_pos} neg={n_neg} sources={sources}")

    if n_pos < args.min_positives or n_neg < args.min_negatives:
        raise SystemExit(
            "ABORTADO: etiquetas insuficientes para entrenamiento supervisado "
            f"(pos={n_pos}, neg={n_neg}). No se usará proxy seed_match."
        )
    if labeled["label"].nunique() < 2:
        raise SystemExit("ABORTADO: se requiere al menos 2 clases (0 y 1).")

    for col in FEATURE_COLS:
        if col not in labeled.columns:
            labeled[col] = np.nan
        labeled[col] = pd.to_numeric(labeled[col], errors="coerce")
        med = labeled[col].median()
        labeled[col] = labeled[col].fillna(med if pd.notna(med) else 0.0)

    X = labeled[FEATURE_COLS]
    y = labeled["label"].astype(int).to_numpy()
    groups = labeled["mirna_id"].astype(str).to_numpy()

    gss = GroupShuffleSplit(n_splits=1, test_size=0.25, random_state=42)
    train_idx, test_idx = next(gss.split(X, y, groups))

    # Validación interna solo para elegir el umbral. El test no participa en esa decisión.
    gss_val = GroupShuffleSplit(n_splits=1, test_size=0.20, random_state=42)
    fit_rel, val_rel = next(gss_val.split(X.iloc[train_idx], y[train_idx], groups[train_idx]))
    fit_idx = train_idx[fit_rel]
    val_idx = train_idx[val_rel]

    X_fit, X_val, X_train, X_test = X.iloc[fit_idx], X.iloc[val_idx], X.iloc[train_idx], X.iloc[test_idx]
    y_fit, y_val, y_train, y_test = y[fit_idx], y[val_idx], y[train_idx], y[test_idx]

    overlap_test = set(groups[train_idx]) & set(groups[test_idx])
    overlap_val = set(groups[fit_idx]) & set(groups[val_idx])
    print(
        f"Split por mirna_id | fit={len(fit_idx)} val={len(val_idx)} "
        f"train={len(train_idx)} test={len(test_idx)} | "
        f"overlap train/test={len(overlap_test)} fit/val={len(overlap_val)}"
    )
    if overlap_test or overlap_val:
        raise SystemExit("ABORTADO: hay miRNA compartidos entre particiones.")
    if len(np.unique(y_val)) < 2 or len(np.unique(y_test)) < 2:
        raise SystemExit("ABORTADO: validación o prueba sin ambas clases; no se pueden calcular AUC/F1.")

    models = {
        "logistic_regression": LogisticRegression(max_iter=1000, class_weight="balanced", random_state=42),
        "random_forest": RandomForestClassifier(
            n_estimators=200,
            max_depth=12,
            min_samples_leaf=5,
            class_weight="balanced_subsample",
            random_state=42,
            n_jobs=-1,
        ),
    }

    # Umbral en validación, con el modelo ajustado solo en fit.
    scaler_val = StandardScaler()
    X_fit_s = scaler_val.fit_transform(X_fit)
    X_val_s = scaler_val.transform(X_val)
    thresholds = {}
    for name, model in models.items():
        model.fit(X_fit_s, y_fit)
        proba_val = model.predict_proba(X_val_s)[:, 1]
        thresholds[name] = choose_threshold(y_val, proba_val)
        print(f"  {name}: umbral validación={thresholds[name]:.3f}")

    # Modelo final: reajuste en todo el train (fit+val). Métricas solo en test.
    scaler = StandardScaler()
    X_train_s = scaler.fit_transform(X_train)
    X_test_s = scaler.transform(X_test)

    results = {}
    fitted = {}
    for name, model in models.items():
        # RF no requiere scaler; LR sí. Guardamos scaler común y aplicamos a ambos
        # para un pipeline homogéneo en producción.
        model.fit(X_train_s, y_train)
        proba = model.predict_proba(X_test_s)[:, 1]
        thr = float(thresholds[name])
        pred = (proba >= thr).astype(int)
        block = {**_metrics(y_test, pred, proba), "threshold": thr}
        # Alias que consume la API / PDF
        block["f1_score"] = block["f1"]
        block["pr_auc"] = block.get("average_precision")
        if block.get("roc_auc") is None or block.get("f1") is None:
            raise SystemExit(f"ABORTADO: métricas incompletas para {name}: {block}")
        results[name] = block
        fitted[name] = model
        print(
            f"  {name}: acc={block['accuracy']:.3f} prec={block['precision']:.3f} "
            f"rec={block['recall']:.3f} F1={block['f1']:.3f} "
            f"AUC={block.get('roc_auc', float('nan')):.3f} "
            f"AP={block.get('average_precision', float('nan')):.3f}"
        )

    # Baseline: predecir siempre la clase mayoritaria del train
    maj = int(pd.Series(y_train).mode().iloc[0])
    base_pred = np.full_like(y_test, maj)
    base_proba = np.full(len(y_test), float(maj))
    base = _metrics(y_test, base_pred, base_proba)
    base["f1_score"] = base["f1"]
    base["pr_auc"] = base.get("average_precision")
    results["majority_baseline"] = base

    best_name = max(
        ("logistic_regression", "random_forest"),
        key=lambda n: results[n].get("average_precision", results[n]["f1"]),
    )
    best_model = fitted[best_name]
    threshold = float(results[best_name]["threshold"])

    version = datetime.now(timezone.utc).strftime("v%Y%m%d%H%M%S")
    out_dir = args.output.expanduser().resolve() / version
    out_dir.mkdir(parents=True, exist_ok=True)

    label_provenance = {
        "positives": "PmiREN degradome (label_source=degradome)",
        "negatives": "synthetic_rewire_within_species",
        "miRTarBase": "not used in this version",
        "counts": {"positives": n_pos, "negatives": n_neg, "sources": sources},
        "excluded_features": ["seed_match"],
        "split": (
            "GroupShuffleSplit by mirna_id: test_size=0.25 held-out; "
            "threshold chosen on validation (20% of train groups); "
            "metrics reported only on test"
        ),
    }

    bundle = {
        "model": best_model,
        "model_name": best_name,
        "scaler": scaler,
        "features": list(FEATURE_COLS),
        "version": version,
        "threshold": threshold,
        "label_provenance": label_provenance,
        "metrics": results,
        "trained_at": datetime.now(timezone.utc).isoformat(),
        "training_rows": int(len(labeled)),
        "all_models": fitted,
    }
    artifact = out_dir / "model_bundle.joblib"
    joblib.dump(bundle, artifact)

    meta = {
        "version": version,
        "best_model": best_name,
        "threshold": threshold,
        "features": FEATURE_COLS,
        "metrics": results,
        "label_provenance": label_provenance,
        "artifact": str(artifact),
    }
    (out_dir / "metrics.json").write_text(json.dumps(meta, indent=2), encoding="utf-8")
    (out_dir / "label_provenance.json").write_text(
        json.dumps(label_provenance, indent=2), encoding="utf-8"
    )
    # Puntero "current" para el backend
    current = args.output.expanduser().resolve() / "current_version.txt"
    current.write_text(version, encoding="utf-8")
    # Copia liviana del meta en raíz production
    (args.output.expanduser().resolve() / "latest_metrics.json").write_text(
        json.dumps(meta, indent=2), encoding="utf-8"
    )

    print(f"\nMejor modelo: {best_name} @ thr={threshold:.3f}")
    print(f"Artefacto: {artifact}")
    print(f"Versión activa: {version}")


if __name__ == "__main__":
    main()
