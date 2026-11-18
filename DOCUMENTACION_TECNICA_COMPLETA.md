# Documentación técnica completa — Pipeline miRNA–mRNA

Documento orientado a mantenimiento. Describe la implementación real del repositorio (no inventa endpoints ni módulos).

Última revisión alineada con: entrenamiento offline PmiREN, inferencia online, Cutadapt/fallback, corrección de `score_binding`, índice seed multi-hit.

---

## 1. Arquitectura general

```
┌──────────────────────────── Offline ────────────────────────────┐
│  PmiREN FTP / pmiren_processed (~95 MB en disco)                │
│       ↓ build_pmiren_dataset.py (opcional)                      │
│  interactions.csv.gz + degradome_sites + mirna_*                │
│       ↓ scripts/prepare_training_dataset.py                     │
│  training_matrix.parquet                                        │
│       ↓ scripts/train_offline.py                                │
│  data/models/production/<version>/model_bundle.joblib           │
└─────────────────────────────────────────────────────────────────┘
                              ↓ artefactos
┌──────────────────────────── Online (FastAPI) ───────────────────┐
│  Upload → QC+Cutadapt → miRBase → Interacciones → Inferencia ML │
│  Secuencias en disco | Metadatos/resultados en SQLite/Postgres  │
│  Visuales en /static/visuals (CORS para Next.js)                │
└─────────────────────────────────────────────────────────────────┘
```

Principios:

1. El dataset científico **no** se carga en PostgreSQL.
2. El entrenamiento **no** corre dentro de los endpoints de usuario.
3. La inferencia online exige un artefacto válido; si falta, error explícito (sin probabilidades inventadas).
4. Etiquetas biológicas positivas actuales: **degradome PmiREN**. miRTarBase queda reservado (cobertura vegetal insuficiente).

---

## 2. Estructura de directorios

```
thesis/
├── app/
│   ├── main.py                 # FastAPI, CORS, static, health
│   ├── core/
│   │   ├── config.py           # rutas, labels, límites QC
│   │   └── ml_features.py      # FEATURE_COLS (sin seed_match)
│   ├── models/models.py        # SQLAlchemy
│   ├── schemas/schemas.py      # Pydantic respuestas
│   ├── api/v1/endpoints/       # routers HTTP
│   └── services/               # lógica de negocio
├── scripts/
│   ├── prepare_training_dataset.py
│   └── train_offline.py
├── build_pmiren_dataset.py     # FTP → dataset compacto
├── data/
│   ├── Secuencias/             # raw/processed por usuario + mature.fa
│   ├── Visuales/               # plots
│   ├── models/production/      # artefactos versionados
│   ├── pmiren_dataset/current/ # dataset científico
│   ├── training/               # matriz preparada
│   └── fixtures/               # demos
├── tests/
├── README.md
└── DOCUMENTACION_TECNICA_COMPLETA.md
```

---

## 3. Modelos de datos (SQLAlchemy)

Archivo: `app/models/models.py`

| Tabla | Rol |
|---|---|
| `users` | Usuario lógico de sesión |
| `input_files` | Metadatos de uploads (ruta en disco) |
| `validation_reports` | Estado QC / peek |
| `mirna_input_summaries` | Resumen colapsado (ruta TSV) |
| `identified_mirnas` | Matches miRBase / novel top-N |
| `transcriptome_reports` | Resumen transcriptoma + `index_path` |
| `transcript_records` | IDs/gene/length **sin secuencia** |
| `interaction_candidates` | Pares + features + label + `ml_probability` |
| `pipeline_job_status` | Jobs en background |
| `ml_model_runs` | Corridas (ahora mayormente **inferencia**) |
| `pmiren_training_interactions` | Opcional: pares curados PmiREN en DB |
| `pmiren_mirnas` | Opcional: catálogo maduros |

Campos añadidos en `interaction_candidates` para evidencia externa: `species`, `psrnatarget_score`, `psrobot_score`, `degradome_category`.

---

## 4. Endpoints HTTP

Prefijo base: `/api/v1`

### Salud

| Método | Ruta | Descripción |
|---|---|---|
| GET | `/` | Estado + `model_available` |
| GET | `/health` | Healthcheck Render |
| GET | `/static/visuals/...` | Plots estáticos |

### Inputs / validación

Definidos en `app/api/v1/endpoints/` (`analysis`, `validation`, etc.):

- Upload de miRNA + transcriptoma
- `GET` de estado de validación / resumen de inputs

### miRBase

- `POST .../mirbase/comparar-guardados/`
- `GET .../mirbase/estadisticas-clasificacion/{user_id}`

### Interacciones

- `POST .../interaction/calcular-interacciones`
- `GET .../interaction/estadisticas-interaccion/{user_id}`

### Machine Learning

| Método | Ruta | Comportamiento |
|---|---|---|
| GET | `/ml/modelo-status` | Valida artefacto offline |
| POST | `/ml/predecir-interacciones/{user_id}` | Inferencia background |
| POST | `/ml/entrenar-interacciones/{user_id}` | **Alias de compatibilidad** → misma inferencia |
| GET | `/ml/metricas/{user_id}` | Runs de usuario + métricas offline |

Si no hay modelo: **HTTP 503** con `modelo_no_disponible`.

---

## 5. Servicios (detalle)

### 5.1 `adapter_trim.py`

- Adaptador: Illumina TruSeq Small RNA 3' `TGGAATTCTCGGGTGCCAAGG`.
- Intenta API Cutadapt (`BackAdapter`); si no, fallback con Hamming y solapes parciales 3'.
- `max_error_rate=0.1`, `min_overlap=6`.
- Emite `TrimStats` (detectados, recortados, cortos/largos, longitudes).
- Usado por `inputs_service` en peek y QC completo; stats JSON junto al colapsado: `*_adapter_qc.json`.

### 5.2 `inputs_service.py`

- Guarda uploads por chunks (máx 1 GB).
- QC miRNA: trim → filtro longitud (configurable; mínimo efectivo 16 nt tras recorte) → colapsado TSV.
- Transcriptoma: valida ≥50 nt, escribe índice `transcript_id/gene_id/length`, metadatos en DB.

### 5.3 `mirbase_service.py`

- Parseo de cabeceras `mature.fa`.
- `seq_index` exacto; `seed_index` → **lista** de referencias (no solo `setdefault` de la primera).
- Tipos: `exact`, `seed`, `full_alignment`, `ambiguous`, `novel`.
- `mismatches=-1` = no aplicable / no verificado como exacto full-length (no se usa 0 falso).
- `species="not_found"` / `"unknown"` cuando corresponde (no `None` silencioso que rompa joins).

### 5.4 `binding_affinity.py` — `score_binding`

Tras `reverse_complement(miRNA)`, la ventana del mRNA se compara por **identidad** con el RC esperado (no se vuelve a complementar).

- Watson–Crick: igualdad con base esperada.
- Wobble G–U: `C→T` o `A→G` en la diana respecto al esperado.
- `indels` **≠** conteo de wobbles (`wobble_pairs` aparte).
- `delta_g`: estimación Xia et al. 1998 (no ViennaRNA experimental).

### 5.5 `interaction_service.py`

- Busca seed RC en transcriptoma (streaming).
- `gene_id` desde índice TSV o cabecera FASTA (`parse_gene_id_from_header`).
- `mrna_expression`: solo si la cabecera trae `TPM=`/`FPKM=`/`expr=`; si no, **null** (no se inventa 0).
- Etiqueta positiva solo vía `lookup_pmiren_label` (degradome). Complementariedad/seed **no** etiquetan solos.
- Negativos sintéticos online: pares sin seed RC y **sin** hit degradome PmiREN (`label_source=synthetic_negative`).

### 5.6 `pmiren_label_index.py`

- Cache LRU de pares degradome desde `interactions.csv.gz`.
- Clave normalizada `(mirna, gene)`.

### 5.7 `mml_service.py` + `model_registry.py`

- Carga `model_bundle.joblib` (modelo, scaler, features, threshold, provenance).
- Predice `ml_probability`; escribe `MLModelRun` en modo `inference_only`.
- Plots: `generar_graficos_inferencia` (no inventa 0.5 si falta la columna).

### 5.8 Scripts offline

**prepare_training_dataset.py**

- Positivos: degradome.
- Negativos: rewire intra-especie + features muestreadas de predicciones unlabeled (evita AP≈1 trivial).
- Informe: `data/training/dataset_validation_report.json`.

**train_offline.py**

- Abort si faltan clases.
- Split `GroupShuffleSplit` por `mirna_id`.
- Compara Logistic Regression, Random Forest y baseline mayoritaria.
- Escribe artefactos versionados + `current_version.txt`.

---

## 6. Features de ML

Definidas en `app/core/ml_features.py`:

```
complementarity, mismatches, delta_g, accessibility,
match_length, num_matches, gaps, mirna_expression
```

Excluido a propósito: `seed_match` (fuga respecto a cómo se generan candidatos).

---

## 7. Librerías y uso

| Librería | Uso |
|---|---|
| FastAPI / Uvicorn | API HTTP |
| SQLAlchemy | ORM / SQLite-Postgres |
| Biopython | FASTA/FASTQ, RC |
| pandas / numpy | tablas, features |
| scikit-learn | LR, RF, métricas, scaler |
| joblib | serializar artefactos |
| matplotlib | plots |
| cutadapt | trim 3' (si disponible) |
| pyarrow | parquet de entrenamiento |
| gzip/csv | dataset PmiREN streaming |

---

## 8. Procedimiento: nueva versión de modelo

1. Actualizar `data/pmiren_dataset/current/` si hay datos nuevos.  
2. `python scripts/prepare_training_dataset.py`  
3. Revisar `dataset_validation_report.json` (positivos/negativos/metodología).  
4. `python scripts/train_offline.py`  
5. Verificar `latest_metrics.json` (AP/F1 vs baseline; desconfiar de AP=1.0).  
6. Desplegar carpeta `data/models/production/` (versión + `current_version.txt`).  
7. `GET /api/v1/ml/modelo-status` en el entorno destino.

---

## 9. Limitaciones conocidas

1. Sin secuencias de mRNA en el FTP PmiREN: el entrenamiento offline mapea MFE CleaveLand → features online (aproximación documentada).  
2. Negativos sintéticos ≠ controles de laboratorio; para publicación considerar PU-learning o negativos validados.  
3. miRTarBase no integrado (prioridad plantas / PmiREN).  
4. `mrna_expression` online solo si viene en la cabecera del transcriptoma.  
5. ΔG es estimación de vecinos próximos, no medida experimental.  
6. Render: artefactos deben ser persistentes; el dataset de 95 MB no debe ir a Postgres.

---

## 10. Pruebas

```
tests/test_adapter_trim.py
tests/test_binding_and_ml.py
tests/test_mirbase_seed.py
tests/test_endpoints.py
```

Ejecutar: `python -m pytest tests/ -q`

Casos clave cubiertos: trim exacto/parcial/mismatch, WC vs wobble, exclusión de `seed_match`, parseo gene_id, seed multi-hit, carga de artefacto si existe.

---

## 11. Compatibilidad Next.js

- CORS: orígenes `localhost:3000` y `3001`.
- Plots: `GET /static/visuals/user_{id}_run_{transcriptome_id}/...`
- Polling: consultar jobs/`validation-status` / `ml/metricas` mientras `estado=procesando`.
