#!/usr/bin/env python3
"""Build an auditable candidate dataset from heterogeneous PmiREN files.
Outputs include candidate interactions, miRNA sequences, precursor/locus annotations, and long-format expression data.

Important: candidates are NOT automatically labeled as confirmed interactions.
Missing pairs are never converted into negative examples.
"""
from __future__ import annotations

import argparse
import csv
import gzip
import json
import re
import shutil
import subprocess
from collections import Counter
from pathlib import Path
from typing import Iterable

import pandas as pd
from Bio import SeqIO

TEXT_EXTS = {".tsv", ".txt", ".csv", ".tab", ".log"}
DATA_EXTS = TEXT_EXTS | {".count", ".exp"}
FASTA_EXTS = {".fa", ".fasta", ".fna", ".fas", ".ffn"}
CHUNK_SIZE = 50_000

MIRNA_ALIASES = {"mirna", "mirnaid", "mirnaname", "mirnaidoriginal", "mirna_gene_id", "smallrna", "srna", "querymirna", "mir"}
TARGET_ALIASES = {"target", "targetid", "targetgene", "targetgeneid", "target_gene_id", "geneid", "mrna", "mrnaid", "transcript", "transcriptid", "targettranscript", "subject", "subjectid"}
SPECIES_ALIASES = {"species", "specie", "organism", "organismname", "speciesname"}
SCORE_ALIASES = {"score", "penalty", "expectation", "expectationscore", "alignment_score", "prediction_score", "energy", "dg", "deltag", "mirnascore"}
POSITION_ALIASES = {"position", "start", "targetstart", "cleavagesite", "siteposition"}

CANDIDATE_FIELDS = [
    "species", "mirna_id_original", "target_id_original", "transcript_id_original",
    "source_type", "source_file", "source_row", "evidence_type", "evidence_status",
    "label", "label_source", "prediction_method", "prediction_score",
    "psrnatarget_score", "psrobot_score", "site_position", "cleavage_position",
    "mfe_perfect", "mfe_site", "mfe_ratio", "allen_score", "degradome_category",
    "degradome_p_value", "experimental_library", "mirna_sequence", "target_sequence",
    "raw_id", "notes"
]
SEQ_FIELDS = ["mirna_id_original", "sequence", "sequence_original", "species", "source_file", "sequence_length", "length_qc"]
MIRNA_ANNOTATION_FIELDS = [
    "species", "pmiren_id", "precursor_id_original", "mirna_family", "chromosome",
    "strand", "precursor_start", "precursor_end", "precursor_sequence",
    "precursor_structure", "precursor_length", "mfe_kcal_mol", "mfe_source",
    "mature_region_start", "mature_region_end", "mature_region_sequence", "mature_region_structure",
    "mature_id_original", "mature_start", "mature_end", "mature_sequence",
    "mature_length", "star_id_original", "star_start", "star_end", "star_sequence",
    "star_length", "source_file", "source_row", "raw_row"
]
EXPRESSION_FIELDS = [
    "species", "mirna_id_original", "pmiren_id_original", "library_id_original",
    "expression_type", "value_original", "value_numeric", "source_file", "source_row",
    "source_column", "notes"
]
ANNOTATION_LOCUS_FIELDS = [
    "species", "chromosome", "strand", "read_id_original", "prediction_id_original",
    "mature_start_raw", "precursor_start_raw", "mature_sequence", "precursor_sequence",
    "mature_length", "precursor_length", "mfe_kcal_mol", "mfe_source",
    "source_file", "source_row", "raw_row", "notes"
]


def norm(value: object) -> str:
    return re.sub(r"[^a-z0-9]+", "", str(value).strip().lower())


def pick_column(columns: Iterable[str], aliases: set[str]):
    by_norm = {norm(c): c for c in columns}
    for alias in aliases:
        if norm(alias) in by_norm:
            return by_norm[norm(alias)]
    # Avoid broad fuzzy matching for short/ambiguous aliases.
    for c in columns:
        nc = norm(c)
        for alias in aliases:
            na = norm(alias)
            if len(na) >= 7 and (nc.startswith(na) or nc.endswith(na)):
                return c
    return None


def is_missing(value: object) -> bool:
    return str(value).strip().lower() in {"", "na", "nan", "none", "null", "n/a", "-"}


def clean(value: object) -> str:
    return "" if is_missing(value) else str(value).strip()


def guess_source(path: Path) -> str:
    lowparts = [part.lower() for part in path.parts]
    name = path.name.lower()
    if "cleaveland" in name or "degradome" in name or "degradome" in lowparts:
        return "degradome_candidate"
    if "psrnatarget" in name or "psrnatarget" in lowparts:
        return "psrnatarget_prediction"
    if "psrobot" in name or "psrobot" in lowparts:
        return "psrobot_prediction"
    if "targetgene" in name or "target_gene_info" in name or "target_gene_info" in lowparts:
        return "target_gene_summary"
    if "mature.count" in name or name.endswith(".count"):
        return "mirna_expression_count"
    if "mature.exp" in name or name.endswith(".exp"):
        return "mirna_expression_normalized"
    if "all-mod_fp_prediction" in name or "all_mod_fp_prediction" in name:
        return "mirna_annotation_locus"
    if "basicinfo" in name or "basic-info" in name or "basic_info" in name:
        return "mirna_precursor_annotation"
    if "target_annotation" in lowparts:
        return "target_annotation"
    if "target_predict" in lowparts:
        return "target_prediction_unspecified"
    if "core_grn" in lowparts:
        return "regulatory_network_not_assumed_mirna_target"
    if "methylation" in lowparts:
        return "rna_modification_annotation"
    if "iso_seq" in lowparts:
        return "mirna_isoform_annotation"
    return "unclassified"


def species_from_path(path: Path, root: Path) -> str:
    excluded = {"ftp_download", "gsm_info", "core_grn", "iso_seq", "methylation", "target_annotation", "target_predict", "degradome", "psrnatarget", "psrobot", "target_gene_info", "mirna_annotation", "mirna_info"}
    try:
        parts = path.relative_to(root).parts[:-1]
    except ValueError:
        parts = path.parts[:-1]
    for part in parts:
        if part.lower() not in excluded and not part.lower().startswith("srr"):
            return part.replace("_", " ")
    # Fallback to species-like filename prefix, but mark it as path-derived in notes.
    stem = path.name
    lower = stem.lower()
    for suffix in ("-mature.count", "-mature.exp", "_mature.count", "_mature.exp",
                   "-all-mod_fp_prediction", "-basic-info", "_basicinfo.tsv",
                   "_targetgene.txt", "_psrobot.tsv", ".cleaveland(1).log",
                   ".cleaveland.log", "_cleaveland.log"):
        if lower.endswith(suffix.lower()):
            stem = stem[:-len(suffix)]
            break
    else:
        stem = path.stem
        for suffix in ("_psRobot", "_targetGene", ".cleaveland", "_cleaveland"):
            stem = stem.replace(suffix, "")
    if "_SRR" in stem:
        stem = stem.split("_SRR", 1)[0]
    return stem.replace("_", " ").strip()


def detect_delimiter(path: Path) -> str:
    if path.suffix.lower() == ".csv":
        return ","
    if path.suffix.lower() in {".tsv", ".tab"}:
        return "\t"
    # Most PmiREN .txt files seen so far are tab-separated.
    with path.open("r", encoding="utf-8-sig", errors="replace") as f:
        sample = "".join(f.readline() for _ in range(5))
    return "\t" if sample.count("\t") >= sample.count(",") else ","


def append_dicts(writer: csv.DictWriter, rows: Iterable[dict], fields: list[str]) -> int:
    n = 0
    for row in rows:
        writer.writerow({field: row.get(field, "") for field in fields})
        n += 1
    return n


def base_candidate(species: str, mirna: str, target: str, source: str, rel: str, rownum: object) -> dict:
    return {
        "species": species, "mirna_id_original": mirna, "target_id_original": target,
        "transcript_id_original": target if re.search(r"\.\d+$", target) else "",
        "source_type": source, "source_file": rel, "source_row": rownum,
        "evidence_type": "computational_prediction" if "prediction" in source else "unknown_source_pair",
        "evidence_status": "candidate_unvalidated", "label": "", "label_source": "unlabeled",
        "prediction_method": source.replace("_prediction", ""), "notes": "No asignar etiqueta positiva/negativa automáticamente."
    }


def parse_cleaveland(path: Path, root: Path, writer: csv.DictWriter) -> tuple[int, dict]:
    text = path.read_text(encoding="utf-8", errors="replace")
    # The log is small compared with the sequence files; parse result blocks, not lines as a table.
    starts = list(re.finditer(r"(?m)^\s*5'\s+([ACGUN]+)\s+3'\s+Transcript:\s+(\S+):(\d+)-(\d+)\s+Slice Site:(\d+)\s*$", text))
    count = 0
    species = species_from_path(path, root)
    if not species and "arabidopsis_thaliana" in text.lower():
        species = "Arabidopsis thaliana"
    for idx, match in enumerate(starts):
        block_start = match.start()
        block_end = starts[idx + 1].start() if idx + 1 < len(starts) else len(text)
        block = text[block_start:block_end]
        query_match = re.search(r"Query:\s*(\S+)", block)
        if not query_match:
            continue
        transcript = match.group(2)
        target_pos = match.group(5)
        def field(pattern: str) -> str:
            found = re.search(pattern, block, re.I)
            return found.group(1).strip() if found else ""
        site_id = field(r"SiteID:\s*(\S+)")
        row = base_candidate(species, query_match.group(1), transcript, "degradome_candidate", str(path.relative_to(root)), idx + 1)
        row.update({
            "transcript_id_original": transcript,
            "evidence_type": "computational_alignment_plus_degradome_evidence",
            "evidence_status": "candidate_with_degradome_support_not_independently_confirmed",
            "prediction_method": "CleaveLand4/GSTAr",
            "site_position": target_pos, "cleavage_position": target_pos,
            "mfe_perfect": field(r"MFE of perfect match:\s*([-+\d.eE]+)"),
            "mfe_site": field(r"MFE of this site:\s*([-+\d.eE]+)"),
            "mfe_ratio": field(r"MFEratio:\s*([-+\d.eE]+)"),
            "allen_score": field(r"Allen et al\. score:\s*([-+\d.eE]+)"),
            "degradome_category": field(r"Degardome Category:\s*(\S+)"),
            "degradome_p_value": field(r"Degradome p-value:\s*([-+\d.eE]+)"),
            "raw_id": site_id,
            "notes": "Parseado de bloque CleaveLand; revisar filtro/postprocesamiento y criterios antes de etiquetar."
        })
        writer.writerow({f: row.get(f, "") for f in CANDIDATE_FIELDS})
        count += 1
    report = {"result_blocks_detected": len(starts), "candidate_blocks_written": count}
    post = re.search(r"Latest-version postprocessing:\s*(\{[^\n]+\})", text)
    if post:
        try:
            report["latest_version_postprocessing"] = json.loads(post.group(1))
        except json.JSONDecodeError:
            report["latest_version_postprocessing"] = post.group(1)
    return count, report



def calculate_mfe(sequence: str) -> tuple[str, str]:
    """Calculate precursor MFE only when ViennaRNA/RNAfold is available."""
    seq = re.sub(r"[^ACGUTN]", "", (sequence or "").upper()).replace("T", "U")
    if not seq or "N" in seq:
        return "", "unavailable_invalid_sequence"
    try:
        import RNA  # type: ignore
        _structure, energy = RNA.fold(seq)
        return str(energy), "ViennaRNA_python"
    except Exception:
        pass
    executable = shutil.which("RNAfold")
    if executable:
        try:
            result = subprocess.run([executable, "--noPS"], input=f">precursor\n{seq}\n",
                                    text=True, capture_output=True, check=True, timeout=30)
            for line in result.stdout.splitlines():
                found = re.search(r"\(\s*(-?\d+(?:\.\d+)?)\s*\)", line)
                if found:
                    return found.group(1), "RNAfold_cli"
        except Exception:
            return "", "RNAfold_error"
    return "", "ViennaRNA_not_installed"


def parse_mirna_basic_info(path: Path, root: Path) -> tuple[list[dict], str]:
    """Parse the actual 22-column headerless miRNA-info example."""
    rel = str(path.relative_to(root))
    fallback_species = species_from_path(path, root)
    df = pd.read_csv(path, sep="\t", header=None, dtype=str, keep_default_na=False,
                     encoding="utf-8-sig", on_bad_lines="warn")
    if df.shape[1] != 22:
        return [], f"Formato basic-info no reconocido: se esperaban 22 columnas y llegaron {df.shape[1]}."
    rows = []
    for idx, values in df.iterrows():
        v = [clean(x) for x in values.tolist()]
        precursor = v[8]
        mfe, mfe_source = calculate_mfe(precursor)
        rows.append({
            "species": v[3] or fallback_species, "pmiren_id": "", "precursor_id_original": v[0],
            "mirna_family": v[2], "chromosome": v[4], "strand": v[5],
            "precursor_start": v[6], "precursor_end": v[7], "precursor_sequence": precursor,
            "precursor_structure": v[9], "precursor_length": len(precursor),
            "mfe_kcal_mol": mfe, "mfe_source": mfe_source,
            "mature_region_start": v[10], "mature_region_end": v[11],
            "mature_region_sequence": v[12], "mature_region_structure": v[13],
            "mature_id_original": v[14], "mature_start": v[15], "mature_end": v[16],
            "mature_sequence": v[17], "mature_length": len(v[17]),
            "star_id_original": v[18], "star_start": v[19], "star_end": v[20],
            "star_sequence": v[21], "star_length": len(v[21]),
            "source_file": rel, "source_row": idx + 1, "raw_row": "\t".join(v)
        })
    return rows, "Formato sin cabecera de 22 columnas; secuencia, estructura y coordenadas preservadas."


def parse_mirna_basicinfo_tsv(path: Path, root: Path) -> tuple[list[dict], str]:
    """Parse the actual 17-column PmiREN headered table."""
    rel = str(path.relative_to(root))
    fallback_species = species_from_path(path, root)
    df = pd.read_csv(path, sep="\t", dtype=str, keep_default_na=False,
                     encoding="utf-8-sig", on_bad_lines="warn")
    required = {"PmiREN_ID", "Species", "miRNA_Family", "Precursor_Seq",
                "Precursor_Structure", "miRNA_Mature", "Mature_Seq"}
    if not required.issubset(set(df.columns)):
        return [], f"Cabecera basicinfo.tsv no reconocida: {list(df.columns)}"
    rows = []
    for idx, r in df.iterrows():
        precursor = clean(r.get("Precursor_Seq", ""))
        mature, star = clean(r.get("Mature_Seq", "")), clean(r.get("Star_Seq", ""))
        mfe, mfe_source = calculate_mfe(precursor)
        rows.append({
            "species": clean(r.get("Species", "")) or fallback_species,
            "pmiren_id": clean(r.get("PmiREN_ID", "")),
            "precursor_id_original": clean(r.get("miRNA_Mature", "")),
            "mirna_family": clean(r.get("miRNA_Family", "")),
            "chromosome": clean(r.get("Chromosome", "")), "strand": clean(r.get("Strand", "")),
            "precursor_start": clean(r.get("Precursor_Start", "")),
            "precursor_end": clean(r.get("Precursor_End", "")),
            "precursor_sequence": precursor, "precursor_structure": clean(r.get("Precursor_Structure", "")),
            "precursor_length": len(precursor), "mfe_kcal_mol": mfe, "mfe_source": mfe_source,
            "mature_region_start": "", "mature_region_end": "",
            "mature_region_sequence": "", "mature_region_structure": "",
            "mature_id_original": clean(r.get("miRNA_Mature", "")),
            "mature_start": clean(r.get("Mature_Start", "")), "mature_end": clean(r.get("Mature_End", "")),
            "mature_sequence": mature, "mature_length": len(mature),
            "star_id_original": clean(r.get("miRNA_Star", "")),
            "star_start": clean(r.get("Star_Start", "")), "star_end": clean(r.get("Star_End", "")),
            "star_sequence": star, "star_length": len(star),
            "source_file": rel, "source_row": idx + 1,
            "raw_row": "\t".join(clean(x) for x in r.tolist())
        })
    return rows, "Tabla PmiREN con cabecera; columnas normalizadas sin descartar las originales."


def parse_fp_prediction(path: Path, root: Path) -> tuple[list[dict], str]:
    """Parse the actual 8-column headerless miRNA_annotation locus file."""
    rel = str(path.relative_to(root))
    species = species_from_path(path, root)
    df = pd.read_csv(path, sep="\t", header=None, dtype=str, keep_default_na=False,
                     encoding="utf-8-sig", on_bad_lines="warn")
    if df.shape[1] != 8:
        return [], f"Formato all-mod_fp_prediction no reconocido: se esperaban 8 columnas y llegaron {df.shape[1]}."
    rows = []
    for idx, r in df.iterrows():
        v = [clean(x) for x in r.tolist()]
        mature, precursor = v[6], v[7]
        mfe, mfe_source = calculate_mfe(precursor)
        rows.append({
            "species": species, "chromosome": v[0], "strand": v[1],
            "read_id_original": v[2], "prediction_id_original": v[3],
            "mature_start_raw": v[4], "precursor_start_raw": v[5],
            "mature_sequence": mature, "precursor_sequence": precursor,
            "mature_length": len(mature), "precursor_length": len(precursor),
            "mfe_kcal_mol": mfe, "mfe_source": mfe_source, "source_file": rel,
            "source_row": idx + 1, "raw_row": "\t".join(v),
            "notes": "Anotación de locus/precursor; no es un par miRNA-blanco."
        })
    return rows, "Formato sin cabecera de 8 columnas; secuencias y coordenadas preservadas."


def parse_expression_table(path: Path, root: Path, writer: csv.DictWriter, chunksize: int) -> tuple[int, str, str]:
    """Convert PmiREN wide mature.count/mature.exp tables to long format, streaming by chunks."""
    rel = str(path.relative_to(root))
    sep = "\t"
    total = 0
    columns_seen = ""
    notes = ""
    try:
        source_row_base = 2  # header is row 1 in the source file
        reader = pd.read_csv(path, sep=sep, dtype=str, chunksize=chunksize,
                             keep_default_na=False, encoding="utf-8-sig", on_bad_lines="warn")
        for chunk in reader:
            cols = list(chunk.columns)
            columns_seen = "|".join(map(str, cols))
            # The observed PmiREN format starts with MIR and MIR_ID, followed by libraries.
            mir_col = pick_column(cols, {"mir", "mirna", "mirnaname", "mirnaid", "name"})
            id_col = pick_column(cols, {"mirid", "pmirenid", "mirnaidoriginal", "basicid"})
            if mir_col is None and len(cols) >= 1:
                mir_col = cols[0]
            if id_col is None and len(cols) >= 2:
                id_col = cols[1]
            if len(cols) < 3 or mir_col is None:
                return total, columns_seen, "Formato de expresión no reconocido: se esperaban identificador(es) y columnas de bibliotecas."
            library_cols = [c for c in cols if c not in {mir_col, id_col}]
            for offset, (_, row) in enumerate(chunk.iterrows()):
                source_row = source_row_base + offset
                mirna = clean(row.get(mir_col, ""))
                pmiren_id = clean(row.get(id_col, "")) if id_col else ""
                if not mirna and not pmiren_id:
                    continue
                for library in library_cols:
                    raw = clean(row.get(library, ""))
                    if raw == "":
                        numeric = ""
                    else:
                        try:
                            numeric = str(float(raw))
                            if numeric.endswith(".0") and "." not in raw:
                                numeric = raw
                        except (ValueError, TypeError):
                            numeric = ""
                    writer.writerow({
                        "species": species_from_path(path, root),
                        "mirna_id_original": mirna,
                        "pmiren_id_original": pmiren_id,
                        "library_id_original": str(library),
                        "expression_type": "raw_count" if path.name.lower().endswith(".count") else "normalized_expression",
                        "value_original": raw,
                        "value_numeric": numeric,
                        "source_file": rel,
                        "source_row": source_row,
                        "source_column": str(library),
                        "notes": "Valor importado literalmente; comprobar documentación para conocer unidades y normalización."
                    })
                    total += 1
            source_row_base += len(chunk)
        notes = "Tabla ancha convertida a formato largo; ceros son valores de expresión/conteo, no etiquetas de interacción."
    except Exception as exc:
        return total, columns_seen, f"Error leyendo tabla de expresión: {exc}"
    return total, columns_seen, notes


def write_rows_gzip(path: Path, fields: list[str], rows: Iterable[dict]) -> int:
    with gzip.open(path, "wt", newline="", encoding="utf-8") as gz:
        writer = csv.DictWriter(gz, fieldnames=fields)
        writer.writeheader()
        count = 0
        for row in rows:
            writer.writerow({f: row.get(f, "") for f in fields})
            count += 1
    return count

def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--input", required=True, help="Directorio raíz de PmiREN descomprimido")
    parser.add_argument("--output", default="output/pmiren_dataset", help="Directorio de salida")
    parser.add_argument("--min-seq-length", type=int, default=15)
    parser.add_argument("--max-seq-length", type=int, default=35)
    parser.add_argument("--chunksize", type=int, default=CHUNK_SIZE)
    parser.add_argument("--progress-every", type=int, default=25, help="Mostrar progreso cada N archivos (reduce la salida de consola).")
    args = parser.parse_args()

    root = Path(args.input).expanduser().resolve()
    out = Path(args.output).expanduser().resolve()
    if not root.is_dir():
        raise SystemExit(f"El directorio de entrada no existe o no es directorio: {root}")
    out.mkdir(parents=True, exist_ok=True)

    if args.chunksize < 1:
        raise SystemExit("--chunksize debe ser mayor que cero")
    if args.progress_every < 1:
        raise SystemExit("--progress-every debe ser mayor que cero")

    audit_rows: list[dict] = []
    report = {
        "input_root": str(root), "output_dir": str(out), "chunk_size": args.chunksize,
        "text_files_seen": 0, "fasta_files_seen": 0, "fasta_records_retained": 0,
        "candidate_rows_written": 0, "candidate_rows_by_source": {}, "duplicate_rows_skipped": 0,
        "cleaveland_logs": {}, "mirna_annotation_rows": 0, "mirna_locus_rows": 0,
        "mfe_rows_computed": 0, "mfe_rows_unavailable": 0, "warnings": [
            "label queda vacío: no se generan negativos por ausencia.",
            "psRNAtarget/psRobot son predicciones computacionales, no confirmación experimental automática.",
            "Los valores numéricos de score se conservan; no se asume su significado biológico sin documentación.",
            "Las secuencias de isoformas no se etiquetan automáticamente como miRNA maduro.",
            "No entrenar un clasificador supervisado hasta definir y validar criterios de etiquetas.",
            "Las energías MFE de precursor solo se calculan si ViennaRNA está instalado; no equivalen a energía de interacción miRNA-target."
        ]
    }
    candidate_path = out / "interaction_candidates.csv.gz"
    seq_path = out / "mirna_sequences.csv.gz"
    expression_path = out / "mirna_expression.csv.gz"
    seen_by_source: Counter = Counter()
    seen_mirna_sequences: set[tuple[str, str, str]] = set()
    mirna_annotations: list[dict] = []
    annotation_loci: list[dict] = []
    annotation_path = out / "mirna_precursor_annotations.csv.gz"
    locus_path = out / "mirna_annotation_loci.csv.gz"

    # Open compressed outputs once. Annotation records are flushed per file to limit memory.
    expression_gz = gzip.open(expression_path, "wt", newline="", encoding="utf-8")
    expression_writer = csv.DictWriter(expression_gz, fieldnames=EXPRESSION_FIELDS)
    expression_writer.writeheader()
    annotation_gz = gzip.open(annotation_path, "wt", newline="", encoding="utf-8")
    annotation_writer = csv.DictWriter(annotation_gz, fieldnames=MIRNA_ANNOTATION_FIELDS)
    annotation_writer.writeheader()
    locus_gz = gzip.open(locus_path, "wt", newline="", encoding="utf-8")
    locus_writer = csv.DictWriter(locus_gz, fieldnames=ANNOTATION_LOCUS_FIELDS)
    locus_writer.writeheader()
    with gzip.open(candidate_path, "wt", newline="", encoding="utf-8") as gz:
        writer = csv.DictWriter(gz, fieldnames=CANDIDATE_FIELDS)
        writer.writeheader()
        for path in sorted(root.rglob("*")):
            if not path.is_file():
                continue
            lowname_scan = path.name.lower()
            known_no_ext = path.suffix == "" and any(token in lowname_scan for token in
                ("basic-info", "basic_info", "all-mod_fp_prediction", "all_mod_fp_prediction"))
            if path.suffix.lower() not in DATA_EXTS and not known_no_ext:
                continue
            report["text_files_seen"] += 1
            rel = str(path.relative_to(root))
            source = guess_source(path)
            species = species_from_path(path, root)
            rows_written = 0
            status, columns, note = "inspected_no_pairs", "", ""

            lowname = path.name.lower()
            if "all-mod_fp_prediction" in lowname or "all_mod_fp_prediction" in lowname:
                try:
                    parsed, note = parse_fp_prediction(path, root)
                    rows_written = append_dicts(locus_writer, parsed, ANNOTATION_LOCUS_FIELDS)
                    report["mirna_locus_rows"] += rows_written
                    report["mfe_rows_computed"] += sum(bool(r.get("mfe_kcal_mol")) for r in parsed)
                    report["mfe_rows_unavailable"] += sum(not bool(r.get("mfe_kcal_mol")) for r in parsed)
                    status = "mirna_annotation_loci_parsed"
                    columns = "chromosome|strand|read_id|prediction_id|mature_coords|precursor_coords|mature_seq|precursor_seq"
                except Exception as exc:
                    status, note = "error", str(exc)
            elif "basic-info" in lowname or "basic_info" in lowname:
                try:
                    parsed, note = parse_mirna_basic_info(path, root)
                    rows_written = append_dicts(annotation_writer, parsed, MIRNA_ANNOTATION_FIELDS)
                    report["mirna_annotation_rows"] += rows_written
                    report["mfe_rows_computed"] += sum(bool(r.get("mfe_kcal_mol")) for r in parsed)
                    report["mfe_rows_unavailable"] += sum(not bool(r.get("mfe_kcal_mol")) for r in parsed)
                    status = "mirna_precursor_info_headerless_parsed"
                    columns = "22-column headerless precursor/mature/star metadata"
                except Exception as exc:
                    status, note = "error", str(exc)
            elif "basicinfo" in lowname:
                try:
                    parsed, note = parse_mirna_basicinfo_tsv(path, root)
                    rows_written = append_dicts(annotation_writer, parsed, MIRNA_ANNOTATION_FIELDS)
                    report["mirna_annotation_rows"] += rows_written
                    report["mfe_rows_computed"] += sum(bool(r.get("mfe_kcal_mol")) for r in parsed)
                    report["mfe_rows_unavailable"] += sum(not bool(r.get("mfe_kcal_mol")) for r in parsed)
                    status = "mirna_precursor_info_tsv_parsed"
                    columns = "|".join(pd.read_csv(path, sep="\t", dtype=str, nrows=0).columns.astype(str))
                except Exception as exc:
                    status, note = "error", str(exc)
            elif source in {"mirna_expression_count", "mirna_expression_normalized"}:
                n, columns, note = parse_expression_table(path, root, expression_writer, args.chunksize)
                rows_written = n
                status = "mirna_expression_long_format" if not note.startswith(("Formato", "Error")) else "unrecognized_expression_format"
                report.setdefault("expression_rows_written", 0)
                report["expression_rows_written"] += n
            elif "cleaveland" in path.name.lower() or ("degradome" in path.name.lower() and path.suffix.lower() == ".log"):
                n, log_info = parse_cleaveland(path, root, writer)
                rows_written += n
                report["cleaveland_logs"][rel] = log_info
                status = "cleaveland_log_parsed"
                note = "Bloques de candidatos extraídos; evidencia no equivale por sí sola a validación experimental independiente."
            elif source == "psrobot_prediction" and path.suffix.lower() in {".tsv", ".tab", ".txt"}:
                # Real supplied format: 3 columns, no header: miRNA, target transcript, psRobot score.
                try:
                    seen_source_rows = set()  # psRobot sample files are small; exact duplicates are skipped and counted.
                    for chunk in pd.read_csv(path, sep="\t", header=None, names=["mirna", "target", "score"], dtype=str, chunksize=args.chunksize, keep_default_na=False, on_bad_lines="warn", encoding="utf-8-sig"):
                        for offset, row in chunk.iterrows():
                            mirna, target = clean(row["mirna"]), clean(row["target"])
                            if not mirna or not target:
                                continue
                            signature = (mirna, target, clean(row["score"]))
                            if signature in seen_source_rows:
                                report["duplicate_rows_skipped"] += 1
                                continue
                            seen_source_rows.add(signature)
                            item = base_candidate(species, mirna, target, source, rel, int(offset) + 1)
                            item.update({"prediction_score": clean(row["score"]), "psrobot_score": clean(row["score"]), "evidence_type": "computational_prediction", "prediction_method": "psRobot", "notes": "Formato sin encabezado: columnas asignadas según archivo real de ejemplo."})
                            writer.writerow({f: item.get(f, "") for f in CANDIDATE_FIELDS})
                            rows_written += 1
                    status = "psrobot_headerless_3_columns"
                    columns = "miRNA_id|target_id|psRobot_score"
                except Exception as exc:
                    status, note = "error", str(exc)
            elif source == "target_gene_summary" or "targetgene" in path.name.lower() or "target_gene_info" in path.name.lower():
                # Summary table has separate score columns; never interpret NA as negative evidence.
                try:
                    sep = detect_delimiter(path)
                    seen_source_rows = set()  # The targetGene summary is a manageable table; detect exact row duplicates.
                    for chunk in pd.read_csv(path, sep=sep, dtype=str, chunksize=args.chunksize, keep_default_na=False, on_bad_lines="warn", encoding="utf-8-sig"):
                        columns = "|".join(chunk.columns.astype(str))
                        for offset, row in chunk.iterrows():
                            mirna, target = clean(row.get("miRNA_gene_ID", "")), clean(row.get("targetgeneID", ""))
                            if not mirna or not target:
                                continue
                            signature = tuple(clean(row.get(c, "")) for c in chunk.columns)
                            if signature in seen_source_rows:
                                report["duplicate_rows_skipped"] += 1
                                continue
                            seen_source_rows.add(signature)
                            item = base_candidate(species, mirna, target, "target_gene_summary", rel, int(offset) + 1)
                            item.update({
                                "evidence_type": "aggregated_prediction_summary",
                                "evidence_status": "candidate_unvalidated",
                                "prediction_method": "PmiREN_targetGene_summary",
                                "psrnatarget_score": clean(row.get("psRNAtarget", "")),
                                "psrobot_score": clean(row.get("psRobot", "")),
                                "prediction_score": "",
                                "raw_id": clean(row.get("ID", "")),
                                "notes": "Tabla resumen; NA significa campo sin dato en esta tabla, no interacción negativa."
                            })
                            writer.writerow({f: item.get(f, "") for f in CANDIDATE_FIELDS})
                            rows_written += 1
                    status = "target_gene_summary_parsed"
                except Exception as exc:
                    status, note = "error", str(exc)
            else:
                try:
                    sep = detect_delimiter(path)
                    header_df = pd.read_csv(path, sep=sep, dtype=str, nrows=0, encoding="utf-8-sig", on_bad_lines="skip")
                    columns_list = list(header_df.columns)
                    columns = "|".join(map(str, columns_list))
                    mirna_col = pick_column(columns_list, MIRNA_ALIASES)
                    target_col = pick_column(columns_list, TARGET_ALIASES)
                    species_col = pick_column(columns_list, SPECIES_ALIASES)
                    score_col = pick_column(columns_list, SCORE_ALIASES)
                    pos_col = pick_column(columns_list, POSITION_ALIASES)
                    if mirna_col and target_col and source not in {"target_annotation", "regulatory_network_not_assumed_mirna_target", "rna_modification_annotation", "mirna_isoform_annotation"}:
                        for chunk in pd.read_csv(path, sep=sep, dtype=str, chunksize=args.chunksize, keep_default_na=False, encoding="utf-8-sig", on_bad_lines="warn"):
                            for offset, row in chunk.iterrows():
                                mirna, target = clean(row.get(mirna_col, "")), clean(row.get(target_col, ""))
                                if not mirna or not target:
                                    continue
                                row_species = clean(row.get(species_col, "")) if species_col else ""
                                item = base_candidate(row_species or species, mirna, target, source, rel, int(offset) + 1)
                                if score_col:
                                    item["prediction_score"] = clean(row.get(score_col, ""))
                                if pos_col:
                                    item["site_position"] = clean(row.get(pos_col, ""))
                                item["notes"] = "Columnas de par detectadas automáticamente; validar semántica en auditoría."
                                writer.writerow({f: item.get(f, "") for f in CANDIDATE_FIELDS})
                                rows_written += 1
                        status = "pair_columns_parsed_chunked"
                    else:
                        status = "read_no_pair_columns"
                        note = "No se emitieron pares: columnas de miRNA/target no reconocidas o tipo de archivo no apto para pares."
                except Exception as exc:
                    status, note = "error", str(exc)

            if source not in {"mirna_annotation_locus", "mirna_precursor_annotation", "mirna_expression_count", "mirna_expression_normalized"}:
                seen_by_source[source] += rows_written
                report["candidate_rows_written"] += rows_written
            audit_rows.append({"relative_path": rel, "file_type": path.suffix.lower(), "status": status, "source_type": source, "rows_emitted": rows_written, "columns": columns, "note": note})
            # No inundar la consola con miles de líneas: mostrar progreso periódico,
            # además de archivos con errores o formatos sin filas reconocidas.
            processed = report["text_files_seen"]
            if processed % args.progress_every == 0 or status == "error" or rows_written == 0:
                print(
                    f"[{processed}] archivos de texto revisados | último: {rel} | "
                    f"estado={status} | filas={rows_written}",
                    flush=True,
                )

    expression_gz.close()
    annotation_gz.close()
    locus_gz.close()

    # FASTA parsing is restricted to explicit miRNA information/annotation folders.
    fasta_files_processed = 0
    with gzip.open(seq_path, "wt", newline="", encoding="utf-8") as gz:
        writer = csv.DictWriter(gz, fieldnames=SEQ_FIELDS)
        writer.writeheader()
        for path in sorted(root.rglob("*")):
            if not path.is_file() or path.suffix.lower() not in FASTA_EXTS:
                continue
            rel_low = str(path.relative_to(root)).lower()
            if path.name.lower() != "mature.fa" and "mirna_info" not in rel_low and "mirna_annotation" not in rel_low:
                continue
            report["fasta_files_seen"] += 1
            fasta_files_processed += 1
            species = species_from_path(path, root)
            try:
                for rec in SeqIO.parse(str(path), "fasta"):
                    sequence_original = str(rec.seq).upper()
                    seq = re.sub(r"[^ACGUN]", "", sequence_original.replace("T", "U"))
                    if not seq:
                        continue
                    key = (species, str(rec.id), seq)
                    if key in seen_mirna_sequences:
                        report["duplicate_rows_skipped"] += 1
                        continue
                    seen_mirna_sequences.add(key)
                    length_ok = args.min_seq_length <= len(seq) <= args.max_seq_length
                    writer.writerow({"mirna_id_original": str(rec.id), "sequence": seq, "sequence_original": sequence_original, "species": species, "source_file": str(path.relative_to(root)), "sequence_length": len(seq), "length_qc": "within_configured_range" if length_ok else "outside_configured_range_preserved"})
                    report["fasta_records_retained"] += 1
            except Exception as exc:
                audit_rows.append({"relative_path": str(path.relative_to(root)), "file_type": "fasta", "status": "error", "source_type": "mirna_sequence", "rows_emitted": 0, "columns": "", "note": str(exc)})
            if fasta_files_processed % args.progress_every == 0:
                print(
                    f"FASTA: {fasta_files_processed} archivos revisados; "
                    f"registros retenidos={report['fasta_records_retained']}",
                    flush=True,
                )

    report["mfe_rows_computed"] = int(report.get("mfe_rows_computed", 0))
    report["mfe_rows_unavailable"] = int(report.get("mfe_rows_unavailable", 0))
    report["expression_output"] = str(expression_path)
    report["annotation_output_rows"] = int(report.get("mirna_annotation_rows", 0))
    report["locus_output_rows"] = int(report.get("mirna_locus_rows", 0))
    if report["mfe_rows_unavailable"]:
        report["warnings"].append("MFE no disponible en algunas/todas las secuencias; instala ViennaRNA/RNAfold. No se inventan energías.")
    report["warnings"].append("Se conservan secuencias fuera del rango configurado y se marcan en length_qc.")
    report["warnings"].append("all-mod_fp_prediction se trata como anotación de locus/precursor, no como interacción miRNA-blanco.")
    report["candidate_rows_by_source"] = dict(seen_by_source)
    report["files_audited"] = len(audit_rows)
    audit_path = out / "audit_files.csv"
    pd.DataFrame(audit_rows).to_csv(audit_path, index=False, encoding="utf-8-sig")
    with (out / "build_report.json").open("w", encoding="utf-8") as f:
        json.dump(report, f, ensure_ascii=False, indent=2)

    print("\nProceso terminado. Aún no es un dataset supervisado listo para entrenar.", flush=True)
    print(json.dumps(report, ensure_ascii=False, indent=2))
    print(f"Auditoría: {audit_path}")
    print(f"Candidatos: {candidate_path}")
    print(f"Secuencias: {seq_path}")
    print(f"Expresión por biblioteca: {expression_path}")
    print(f"Anotaciones precursor/maduro/star: {annotation_path}")
    print(f"Loci de miRNA_annotation: {locus_path}")


if __name__ == "__main__":
    main()
