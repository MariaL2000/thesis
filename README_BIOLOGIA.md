# Cómo funciona el análisis, desde la biología

Este documento explica el recorrido biológico de una muestra: desde las lecturas de secuenciación hasta la probabilidad de que un miRNA regule un mRNA. El README técnico de la API sigue en `README.md`.

## Qué pregunta responde el sistema

En plantas bajo sequía, muchos genes se apagan o se encienden. Una parte de ese control la hacen los **microRNA (miRNA)**: ARN pequeños, de unos 21 nucleótidos, que se pegan a un **RNA mensajero (mRNA)** y favorecen su corte o frenan su traducción.

El sistema recibe dos archivos del mismo experimento:

1. **Small RNA-seq**: lecturas cortas, donde están los miRNA maduros.
2. **Transcriptoma**: secuencias de mRNA (cDNA) de la planta.

La salida es una lista de pares miRNA–mRNA con medidas de unión y una probabilidad del modelo de que ese par sea una interacción real.

## 1. Corte de secuencias (adaptador y longitud)

En la librería Illumina de small RNA, cada fragmento biológico queda flanqueado por adaptadores. El adaptador 3' de TruSeq Small RNA empieza por:

`TGGAATTCTCGGGTGCCAAGG`

Esa secuencia está en `data/adapters/illumina_truseq_smallrna_3p.fa`. Si cambia el kit, se edita ese archivo; el código la relee.

Cutadapt busca el adaptador al final de la lectura y lo recorta. Lo que queda es el inserto biológico. Si el adaptador no se recorta, la secuencia parece más larga y deja de coincidir con el miRNA maduro.

Después se aplica el filtro de longitud:

- Por defecto se conservan lecturas de **18 a 25 nt**, el rango habitual de un miRNA maduro.
- Se puede ampliar hasta **30 nt** cuando el experimento incluye miRNA vegetales un poco más largos.
- Lecturas más cortas suelen ser productos de degradación; las más largas suelen ser otros ARN pequeños o insertos mal recortados.

Las bases se normalizan a ADN (`U` pasa a `T`) para poder comparar con `mature.fa`.

## 2. Control de calidad y colapso

Se descartan lecturas vacías, con demasiadas `N` o fuera del rango de longitud. El informe de Cutadapt guarda cuántas lecturas entraron, cuántas llevaban adaptador y cuántas se escribieron.

Muchas lecturas son copias idénticas del mismo miRNA. El **colapso** junta secuencias iguales y cuenta cuántas veces aparecen. Ese conteo es la abundancia: un miRNA muy leído es un candidato más expresado en esa muestra.

## 3. Identificación contra miRBase

`data/Secuencias/mature.fa` es el catálogo de miRNA maduros. Cada encabezado trae el nombre, el identificador MIMAT y la especie, por ejemplo:

`osa-miR156a MIMAT... Oryza sativa`

La secuencia colapsada se busca por coincidencia exacta. Si coincide, el sistema anota `mirbase_id`, especie y familia. Si no coincide, la secuencia queda como candidata nueva (`novel`): puede ser un miRNA no catalogado o ruido, y no se descarta solo por eso.

## 4. El transcriptoma

El segundo archivo aporta los mRNA. Se aceptan FASTA/FASTQ, también comprimidos. Una secuencia de transcriptoma se usa si tiene al menos **50 nt**: por debajo de eso no hay sitio suficiente para alojar un miRNA.

El índice del transcriptoma vive en disco. La base de datos guarda el resumen (cuántos transcritos, longitudes, archivo), no una fila por cada mRNA.

## 5. Dónde se pega el miRNA: el seed

En plantas, el reconocimiento empieza por el **seed**, las posiciones 2 a 8 del miRNA (índices 1 a 8 de la secuencia). El mRNA no contiene el seed: contiene su **complemento reverso**.

Ejemplo conceptual:

- Seed del miRNA: `UGACAGA`
- Sitio en el mRNA: el complemento reverso de esa ventana

El sistema recorre cada mRNA buscando ese complemento reverso. Cuando lo encuentra, alinea el miRNA completo sobre esa región y mide la unión. Un hallazgo de seed **no** etiqueta el par como interacción verdadera: solo indica que hay un sitio candidato.

## 6. Medidas biológicas de la unión

Para cada sitio se calculan:

| Medida | Qué significa |
|---|---|
| Complementariedad | Fracción de bases emparejadas (A-U, G-C y el balanceo G-U) |
| Mismatches | Bases que no emparejan |
| Longitud del match y huecos | Cuánto del dúplex está alineado y si hay inserciones |
| ΔG | Energía libre aproximada del dúplex, en kcal/mol. Más negativa = unión más estable |
| Accesibilidad | Fracción A/U en la ventana del sitio. Una región rica en A/U suele estar menos estructurada y el miRNA entra con más facilidad |
| Expresión del miRNA | Abundancia tras el colapso |

La energía usa vecinos próximos de ARN (parámetros de Xia et al., 1998) con una penalización por desapareamiento. Es una estimación reproducible para priorizar pares. No reemplaza un cálculo de estructura como el de ViennaRNA.

Estas medidas son las variables del modelo. `seed_match` se guarda para interpretar el sitio, pero **no entra** en el vector de predicción: el propio buscador de candidatos ya exige el seed, así que usarlo como predictor inflaría el resultado.

## 7. Etiquetas del entrenamiento

El modelo no aprende de “todo lo que no está en una base de datos es negativo”.

- **Positivos**: pares con evidencia de degradoma en PmiREN. El degradoma captura fragmentos de mRNA cortados, una huella experimental de que el miRNA actuó sobre ese transcrito.
- **Negativos**: pares sintéticos dentro de la misma especie, reasignando miRNA y mRNA que no aparecen como positivos. Están documentados como `synthetic_negative`. No son controles de laboratorio.

miRTarBase no se usa en esta versión: su cobertura en plantas es escasa frente al degradoma.

La matriz queda en `data/training/training_matrix.parquet` (12 000 positivos y 12 000 negativos en el entrenamiento actual).

## 8. Entrenamiento y métricas

`scripts/train_offline.py` entrena fuera de la API.

1. Separa los datos por `mirna_id`. Un mismo miRNA no puede estar a la vez en entrenamiento y en prueba: si se partiera al azar por pares, el modelo vería el mismo miRNA en ambos lados y las métricas saldrían infladas.
2. El 25 % de los grupos queda como **prueba**, intacto hasta el final.
3. Dentro del entrenamiento, otro 20 % de grupos forma la **validación**. Ahí se elige el umbral de probabilidad que maximiza el F1.
4. El modelo final se reajusta con todo el entrenamiento y se evalúa **solo en la prueba**.

Se comparan regresión logística y random forest contra una línea base que predice siempre la clase mayoritaria. Gana el modelo con mejor precisión media (average precision) en la prueba.

Métricas que deben quedar escritas en `metrics.json` y en `latest_metrics.json`:

- **Accuracy**: fracción de pares bien clasificados.
- **Precision**: de los pares que el modelo marca como interacción, cuántos lo eran.
- **Recall**: de las interacciones verdaderas, cuántas recuperó.
- **F1**: equilibrio entre precision y recall.
- **ROC AUC**: capacidad de ordenar un positivo por encima de un negativo, sin depender del umbral.
- **PR AUC** (`average_precision`): lo mismo, mirando la curva precision-recall.

La versión activa se anota en `data/models/production/current_version.txt`.

En el análisis de un usuario **no se reentrena**. Esos pares todavía no tienen etiqueta de degradoma, así que no se puede recalcular accuracy sobre la muestra nueva. La inferencia carga el artefacto, asigna `ml_probability` y copia las métricas de la prueba offline. Por eso el PDF y `GET` de métricas deben mostrar números, no `None`.

## 9. Qué significa un resultado alto

Una probabilidad alta dice que el par se parece, en complementariedad, energía, accesibilidad y expresión, a los pares de degradoma con los que se entrenó el modelo. Sigue siendo una priorización computacional. La confirmación biológica (degradoma propio, 5' RACE, reportero o qPCR del mRNA diana) queda fuera de este pipeline.

## Cómo repetir el entrenamiento

```powershell
cd D:\Trabajo\Lesyani\thesis
python scripts/prepare_training_dataset.py
python scripts/train_offline.py
```

Al terminar, `data/models/production/latest_metrics.json` debe contener `accuracy`, `precision`, `recall`, `f1` / `f1_score` y `roc_auc` del modelo elegido. Si alguno falta, la inferencia se detiene en lugar de publicar métricas vacías.
