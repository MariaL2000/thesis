"""Contrato de features compartido entre entrenamiento offline e inferencia online.

IMPORTANTE metodológico:
- `seed_match` NO entra en FEATURE_COLS (fuga de información respecto a cómo
  se generan candidatos online).
- Etiquetas científicas actuales: degradome PmiREN (no miRTarBase; escaso en plantas).
- Negativos: solo `synthetic_negative` documentados (no ausencia en la BD).
"""
from __future__ import annotations

FEATURE_COLS = [
    "complementarity",
    "mismatches",
    "delta_g",
    "accessibility",
    "match_length",
    "num_matches",
    "gaps",
    "mirna_expression",
]

# Excluidas a propósito del vector X
EXCLUDED_FROM_X = ["seed_match", "label", "label_source", "psrnatarget_score", "psrobot_score"]

ARTIFACT_BUNDLE_KEYS = (
    "model",
    "scaler",
    "features",
    "version",
    "threshold",
    "label_provenance",
    "metrics",
    "trained_at",
    "training_rows",
)
