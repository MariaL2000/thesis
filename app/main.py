from pathlib import Path

from fastapi import FastAPI
from fastapi.middleware.cors import CORSMiddleware
from fastapi.staticfiles import StaticFiles

from app.api.v1.endpoints import (
    analysis,
    interaction_analysis,
    mirbase_analysis,
    mml_interaction,
    report,
    results,
    validation,
)
from app.core.config import VISUALS_DIR
from app.models import models as _models  # noqa: F401  — registra tablas en Base.metadata
from app.models.models import Base
from app.services.database import engine, ensure_sqlite_columns

Base.metadata.create_all(bind=engine)
ensure_sqlite_columns()

app = FastAPI(
    title="Pipeline Bioinformático miRNA",
    version="1.1",
    description="API para análisis de interacción miRNA-mRNA; ML por artefactos offline",
)

# Next.js / frontends locales
app.add_middleware(
    CORSMiddleware,
    allow_origins=[
        "http://localhost:3000",
        "http://127.0.0.1:3000",
        "http://localhost:3001",
        "http://127.0.0.1:3001",
    ],
    allow_credentials=True,
    allow_methods=["*"],
    allow_headers=["*"],
)

VISUALS_DIR.mkdir(parents=True, exist_ok=True)
app.mount("/static/visuals", StaticFiles(directory=str(VISUALS_DIR)), name="visuals")

app.include_router(analysis.router, prefix="/api/v1", tags=["Análisis Estadístico y Visual"])
app.include_router(mirbase_analysis.router, prefix="/api/v1", tags=["Comparación miRBase"])
app.include_router(
    interaction_analysis.router,
    prefix="/api/v1",
    tags=["Predicción y Características de Interacción"],
)
app.include_router(mml_interaction.router, prefix="/api/v1", tags=["Machine Learning e Interacciones"])
app.include_router(validation.router, prefix="/api/v1", tags=["Novelty score y validaciones"])
app.include_router(report.router, prefix="/api/v1")
app.include_router(results.router, prefix="/api/v1")


@app.get("/")
def read_root():
    from app.services.model_registry import bundle_status

    ml = bundle_status()
    return {
        "message": "API de análisis de miRNA funcionando correctamente",
        "visuals_static": "/static/visuals/",
        "ml_status": "/api/v1/ml/modelo-status",
        "model_available": bool(ml.get("available")),
        "model_version": ml.get("version"),
    }


@app.get("/health")
def health():
    """Healthcheck para Render / orquestadores."""
    from app.services.model_registry import bundle_status

    ml = bundle_status()
    return {
        "status": "ok",
        "model_available": bool(ml.get("available")),
        "model_version": ml.get("version"),
        "model_error": None if ml.get("available") else ml.get("error"),
    }
