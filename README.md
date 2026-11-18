# Pipeline miRNA–mRNA — API FastAPI

Sistema para identificar y priorizar interacciones miRNA–mRNA a partir de small RNA-seq y un transcriptoma: QC (Cutadapt), miRBase, features de unión, y **inferencia ML con modelos entrenados offline** sobre PmiREN (degradome).

SQLite en local; PostgreSQL en la nube (p. ej. Render). Las secuencias y el dataset científico (~95 MB) viven en **disco**; la DB solo guarda metadatos, matches e interacciones de usuario.

---

## Arquitectura ML (importante)

| Fase | Qué hace | Dónde |
|---|---|---|
| **A. Offline** | Prepara dataset PmiREN + entrena + versiona artefactos | `scripts/prepare_training_dataset.py`, `scripts/train_offline.py` |
| **B. Despliegue** | Copia `data/models/production/` al entorno | joblib + `metrics.json` + `current_version.txt` |
| **C. Online** | Usuario sube datos → candidatos → **solo infiere** | `POST /api/v1/ml/predecir-interacciones/{user_id}` |

- El backend **no** reentrena con cada análisis.
- **No** usa proxy `seed_match` como etiqueta biológica.
- `seed_match` **no** entra en el vector X (`app/core/ml_features.py`).
- Etiquetas positivas científicas: **degradome PmiREN** (no miRTarBase; cobertura vegetal insuficiente).
- Negativos de entrenamiento: sintéticos documentados (rewire + features de predicciones unlabeled).

---

## Requisitos

Python 3.10+ y dependencias:

```powershell
cd D:\Trabajo\Lesyani\thesis
python -m venv .venv
.\.venv\Scripts\Activate.ps1
python -m pip install -r requirements.txt
```

Dataset científico (opcional para inferencia; obligatorio para reentrenar):

- Colocar/extraer en `data/pmiren_dataset/current/` (o junction a `pmiren_processed/`).
- Debe incluir al menos `interactions.csv.gz`.

---

## Entrenamiento offline

```powershell
python scripts/prepare_training_dataset.py --max-positives 12000
python scripts/train_offline.py
```

Salidas:

- `data/training/training_matrix.parquet` + `dataset_validation_report.json`
- `data/models/production/<version>/model_bundle.joblib`
- `data/models/production/current_version.txt`
- `data/models/production/latest_metrics.json`

Comprobar:

```powershell
# Tras levantar la API
curl http://127.0.0.1:8000/api/v1/ml/modelo-status
curl http://127.0.0.1:8000/health
```

---

## Arranque API

```powershell
Remove-Item .\analisis_bio.db -ErrorAction SilentlyContinue
python -m uvicorn app.main:app --reload
```

- API: http://127.0.0.1:8000  
- Swagger: http://127.0.0.1:8000/docs  
- Visuales estáticos (Next.js): http://127.0.0.1:8000/static/visuals/  
- CORS habilitado para `localhost:3000` / `3001`

---

## Flujo online (orden)

1. `POST /api/v1/upload-inputs/` — miRNA + transcriptoma  
2. `GET /api/v1/validation-status/{user_id}` — QC (adaptador Illumina TruSeq Small RNA 3' con tolerancia a errores)  
3. `POST /api/v1/mirbase/comparar-guardados/` → estadísticas de clasificación  
4. `POST /api/v1/interaction/calcular-interacciones` → candidatos + features  
5. `POST /api/v1/ml/predecir-interacciones/{user_id}` — **inferencia** (falla 503 si no hay artefacto)  
6. Informe / plots / métricas

Fixtures: `data/fixtures/demo_mirna.fa`, `data/fixtures/demo_transcriptome.fa`.

---

## Política de almacenamiento

| En disco | En DB |
|---|---|
| FASTA/FASTQ crudos, colapsados, índices | `User`, `InputFile`, `ValidationReport`, jobs |
| Dataset PmiREN (~95 MB) | **No** — solo fuente de entrenamiento |
| Artefactos ML (`data/models/production/`) | Metadatos de corridas de inferencia en `MLModelRun` |
| Plots en `data/Visuales/` | Rutas / resúmenes |

---

## Despliegue en Render (notas)

1. Incluir en el release (o volumen persistente) `data/models/production/` con al menos una versión y `current_version.txt`.  
2. **No** subir el dataset de 95 MB a PostgreSQL ni descargarlo en cada deploy.  
3. El storage efímero de Render no sirve para conservar modelos entre reinicios: usa disco persistente o empaqueta artefactos pequeños en el repo.  
4. Healthcheck: `GET /health` (reporta `model_available`).  
5. Si no hay modelo válido, la API **no** inventa probabilidades: responde error explícito.

---

## Tests

```powershell
python -m pytest tests/ -q
# o smoke directo:
python -c "from tests.test_adapter_trim import *; test_exact_adapter_trim(); print('ok')"
```

---

## Documentación detallada

Ver **[DOCUMENTACION_TECNICA_COMPLETA.md](DOCUMENTACION_TECNICA_COMPLETA.md)** (arquitectura, endpoints, servicios, etiquetas, limitaciones).

Para reconstruir el dataset desde el FTP PmiREN:

```powershell
python build_pmiren_dataset.py --input FTP_download --output output/pmiren_dataset
```
