#!/usr/bin/env python3
"""Construye un dataset compacto de interacciones miRNA–blanco desde PmiREN3.1.

Diseño (espacio + utilidad para entrenamiento):
  - Eje principal: Target_gene_info/*_targetGene.txt (pares + scores reales).
  - Enriquecimiento: psRNAtarget headerless (sitio), maduros FASTA, expresión agregada.
  - Degradome CleaveLand → tabla aparte (features densas, no columnas vacías en el master).
  - NO se explotan matrices .count/.exp a formato largo (millones de ceros).
  - NO se inventan negativos por ausencia de par.
  - label=1 solo con evidencia degradome; predicciones quedan unlabeled.

Salidas (gzip):
  interactions.csv.gz
  mirna_sequences.csv.gz
  mirna_catalog.csv.gz
  mirna_expression_summary.csv.gz
  degradome_sites.csv.gz
  audit_files.csv
  build_report.json
"""
from __future__ import annotations

import argparse
import csv
import gzip
import json
import re
from collections import Counter
from pathlib import Path
from typing import Iterable, Iterator, Optional

import pandas as pd

CHUNK_SIZE = 100_000

# --- Esquemas compactos (solo columnas que el FTP rellena de verdad) ---
INTERACTION_FIELDS = [
    "species",
    "mirna_id",
    "target_id",
    "gene_id",
    "mirna_sequence",
    "psrnatarget_score",
    "psrobot_score",
    "degradome_category",
    "alignment_length",
    "site_start",
    "site_end",
    "label",
    "label_source",
    "evidence_type",
    "source_file",
]

SEQ_FIELDS = [
    "species",
    "mirna_id",
    "sequence",
    "sequence_length",
    "source_file",
]

CATALOG_FIELDS = [
    "species",
    "pmiren_id",
    "mirna_id",
    "mirna_family",
    "chromosome",
    "strand",
    "mature_sequence",
    "mature_length",
    "star_id",
    "star_sequence",
    "source_file",
]

EXPRESSION_SUMMARY_FIELDS = [
    "species",
    "mirna_id",
    "n_libraries",
    "n_nonzero",
    "mean_rpm",
    "max_rpm",
    "source_file",
]

DEGRADOME_FIELDS = [
    "species",
    "mirna_id",
    "target_id",
    "cleavage_position",
    "site_start",
    "site_end",
    "mfe_perfect",
    "mfe_site",
    "mfe_ratio",
    "allen_score",
    "degradome_category",
    "degradome_p_value",
    "experimental_library",
    "site_id",
    "source_file",
]


def clean(value: object) -> str:
    if value is None:
        return ""
    text = str(value).strip()
    if text.lower() in {"", "na", "nan", "none", "null", "n/a", "-", "n.a."}:
        return ""
    return text


def to_float_str(value: object) -> str:
    text = clean(value)
    if not text:
        return ""
    try:
        return str(float(text))
    except (TypeError, ValueError):
        return ""


def gene_from_transcript(target_id: str) -> str:
    """Quita sufijo de isoforma tipo AT4G22030.1 → AT4G22030 cuando aplica."""
    if re.match(r"^AT[1-5MC]G\d+\.\d+$", target_id, re.I):
        return target_id.rsplit(".", 1)[0]
    if re.search(r"\.\d+$", target_id) and target_id.count(".") == 1:
        return target_id.rsplit(".", 1)[0]
    return target_id


def resolve_pmiren_root(path: Path) -> Path:
    """Acepta FTP_download/ o FTP_download/FTP_download/."""
    path = path.expanduser().resolve()
    if (path / "GSM_info").is_dir() and (path / "miRNA_info").is_dir():
        return path
    nested = path / "FTP_download"
    if (nested / "GSM_info").is_dir() and (nested / "miRNA_info").is_dir():
        return nested
    raise SystemExit(
        f"No se encontró la raíz PmiREN (GSM_info + miRNA_info) bajo: {path}"
    )


def species_from_filename(name: str, suffixes: tuple[str, ...]) -> str:
    stem = name
    lower = name.lower()
    for suffix in suffixes:
        if lower.endswith(suffix.lower()):
            stem = name[: -len(suffix)]
            break
    if "_SRR" in stem:
        stem = stem.split("_SRR", 1)[0]
    return stem.replace("_", " ").strip()


def evidence_and_label(
    psrna: str, psrobot: str, degradome: str
) -> tuple[str, str, str]:
    """Devuelve (evidence_type, label, label_source)."""
    has_p = bool(psrna)
    has_r = bool(psrobot)
    has_d = bool(degradome)
    parts = []
    if has_p:
        parts.append("psrnatarget")
    if has_r:
        parts.append("psrobot")
    if has_d:
        parts.append("degradome")
    evidence = "+".join(parts) if parts else "unspecified"

    if has_d:
        return evidence, "1", "degradome"
    if has_p or has_r:
        return evidence, "", "computational_prediction"
    return evidence, "", "unlabeled"


def open_csv_gz(path: Path, fields: list[str]):
    fh = gzip.open(path, "wt", newline="", encoding="utf-8")
    writer = csv.DictWriter(fh, fieldnames=fields, extrasaction="ignore")
    writer.writeheader()
    return fh, writer


def parse_fasta_simple(path: Path) -> Iterator[tuple[str, str]]:
    """Parser FASTA mínimo (sin Biopython) para no exigir Bio en el builder."""
    seq_id = None
    chunks: list[str] = []
    with path.open("r", encoding="utf-8", errors="replace") as fh:
        for line in fh:
            line = line.strip()
            if not line:
                continue
            if line.startswith(">"):
                if seq_id is not None:
                    yield seq_id, "".join(chunks)
                seq_id = line[1:].split()[0]
                chunks = []
            else:
                chunks.append(line.upper().replace("T", "U"))
        if seq_id is not None:
            yield seq_id, "".join(chunks)


def index_mature_sequences(
    mirna_info: Path,
    progress_every: int,
    species_filter: Optional[set[str]] = None,
) -> tuple[dict[str, str], list[dict], dict]:
    """Índice mirna_id → secuencia + filas para mirna_sequences.csv.gz."""
    index: dict[str, str] = {}
    rows: list[dict] = []
    report = {"fasta_files": 0, "records": 0, "duplicates_kept_first": 0}
    files = sorted(mirna_info.rglob("*_mature.fa"))
    if species_filter:
        files = [
            p
            for p in files
            if species_from_filename(p.name, ("_mature.fa",)).lower() in species_filter
        ]
    for i, path in enumerate(files, 1):
        species = species_from_filename(path.name, ("_mature.fa",))
        report["fasta_files"] += 1
        rel = str(path)
        try:
            for mirna_id, seq in parse_fasta_simple(path):
                seq = re.sub(r"[^ACGUN]", "", seq)
                if not seq:
                    continue
                if mirna_id in index:
                    report["duplicates_kept_first"] += 1
                else:
                    index[mirna_id] = seq
                rows.append(
                    {
                        "species": species,
                        "mirna_id": mirna_id,
                        "sequence": seq,
                        "sequence_length": len(seq),
                        "source_file": rel,
                    }
                )
                report["records"] += 1
        except Exception as exc:  # noqa: BLE001
            report.setdefault("errors", []).append(f"{path}: {exc}")
        if i % progress_every == 0:
            print(f"[FASTA] {i}/{len(files)} | secuencias={report['records']}", flush=True)
    return index, rows, report


def build_sequence_resolver(index: dict[str, str]) -> dict[str, str]:
    """
    PmiREN a veces usa Ath-miR12252a en targetGene y Ath-miR12252 en mature.fa.
    Resolver exacto + variantes de sufijo de miembro (letra final).
    """
    resolver = dict(index)
    # Agrupar por stem sin letra final de locus (…12252a → …12252)
    by_stem: dict[str, list[str]] = {}
    for mid, seq in index.items():
        resolver.setdefault(mid.lower(), seq)
        if re.search(r"[a-z]$", mid) and not mid[-2:-1].isdigit():
            # solo si termina en letra tras dígito: miR156a, miR12252a
            if len(mid) >= 2 and mid[-2].isdigit():
                stem = mid[:-1]
                by_stem.setdefault(stem, []).append(mid)
                by_stem.setdefault(stem.lower(), []).append(mid)

    for stem, members in by_stem.items():
        # Si el stem no existe y todos los miembros comparten secuencia, mapear stem → seq
        seqs = {index[m] for m in members if m in index}
        if stem not in resolver and len(seqs) == 1:
            resolver[stem] = next(iter(seqs))
        # Si existe el stem y falta el miembro con letra, mapear miembro → stem seq
        if stem in index:
            for m in members:
                resolver.setdefault(m, index[stem])
                resolver.setdefault(m.lower(), index[stem])
    return resolver


def lookup_sequence(resolver: dict[str, str], mirna_id: str) -> str:
    if not mirna_id:
        return ""
    if mirna_id in resolver:
        return resolver[mirna_id]
    low = mirna_id.lower()
    if low in resolver:
        return resolver[low]
    # Ath-miR12252a → Ath-miR12252
    if len(mirna_id) >= 2 and mirna_id[-1].isalpha() and mirna_id[-2].isdigit():
        stem = mirna_id[:-1]
        if stem in resolver:
            return resolver[stem]
        if stem.lower() in resolver:
            return resolver[stem.lower()]
    # Ath-miR12252 → Ath-miR12252a (si solo hay una variante indexada)
    for suffix in "abcdefghijklmnopqrstuvwxyz":
        cand = mirna_id + suffix
        if cand in resolver:
            return resolver[cand]
    return ""


def parse_basicinfo_tsv(path: Path) -> list[dict]:
    df = pd.read_csv(path, sep="\t", dtype=str, keep_default_na=False, encoding="utf-8-sig")
    required = {"PmiREN_ID", "Species", "miRNA_Mature", "Mature_Seq"}
    if not required.issubset(df.columns):
        return []
    out = []
    rel = str(path)
    for _, r in df.iterrows():
        mature = clean(r.get("Mature_Seq", ""))
        if not mature or mature == "-":
            mature = ""
        out.append(
            {
                "species": clean(r.get("Species", "")) or species_from_filename(path.name, ("_basicinfo.tsv",)),
                "pmiren_id": clean(r.get("PmiREN_ID", "")),
                "mirna_id": clean(r.get("miRNA_Mature", "")),
                "mirna_family": clean(r.get("miRNA_Family", "")),
                "chromosome": clean(r.get("Chromosome", "")),
                "strand": clean(r.get("Strand", "")),
                "mature_sequence": mature.replace("T", "U"),
                "mature_length": len(mature) if mature else 0,
                "star_id": clean(r.get("miRNA_Star", "")),
                "star_sequence": clean(r.get("Star_Seq", "")).replace("T", "U"),
                "source_file": rel,
            }
        )
    return out


def load_psrnatarget_sites(path: Path) -> dict[tuple[str, str], dict]:
    """Formato real: 6 cols sin cabecera → miRNA, target, alen, start, end, score."""
    sites: dict[tuple[str, str], dict] = {}
    for chunk in pd.read_csv(
        path,
        sep="\t",
        header=None,
        names=["mirna", "target", "alen", "start", "end", "score"],
        dtype=str,
        chunksize=CHUNK_SIZE,
        keep_default_na=False,
        encoding="utf-8-sig",
        on_bad_lines="skip",
    ):
        for _, row in chunk.iterrows():
            mirna, target = clean(row["mirna"]), clean(row["target"])
            if not mirna or not target:
                continue
            key = (mirna, target)
            score = to_float_str(row["score"])
            # Conservar el de menor expectation (mejor) si hay duplicados.
            prev = sites.get(key)
            if prev and prev.get("score") and score:
                try:
                    if float(score) >= float(prev["score"]):
                        continue
                except ValueError:
                    pass
            sites[key] = {
                "alignment_length": clean(row["alen"]),
                "site_start": clean(row["start"]),
                "site_end": clean(row["end"]),
                "score": score,
            }
    return sites


def summarize_expression(path: Path, species: str) -> list[dict]:
    """Agrega RPM por miRNA (mean/max) sin expandir a formato largo."""
    df = pd.read_csv(path, sep="\t", dtype=str, keep_default_na=False, encoding="utf-8-sig")
    if df.empty or "MIR" not in df.columns:
        # Algunas matrices usan MIR como primera columna con otro nombre
        if len(df.columns) < 2:
            return []
        mir_col = df.columns[0]
    else:
        mir_col = "MIR"
    id_cols = {mir_col}
    if "MIR_ID" in df.columns:
        id_cols.add("MIR_ID")
    lib_cols = [c for c in df.columns if c not in id_cols]
    if not lib_cols:
        return []
    numeric = df[lib_cols].apply(pd.to_numeric, errors="coerce").fillna(0.0)
    out = []
    rel = str(path)
    for idx, mirna in enumerate(df[mir_col].tolist()):
        mirna = clean(mirna)
        if not mirna:
            continue
        vals = numeric.iloc[idx]
        n_nonzero = int((vals > 0).sum())
        out.append(
            {
                "species": species,
                "mirna_id": mirna,
                "n_libraries": len(lib_cols),
                "n_nonzero": n_nonzero,
                "mean_rpm": f"{float(vals.mean()):.6g}",
                "max_rpm": f"{float(vals.max()):.6g}",
                "source_file": rel,
            }
        )
    return out


_CLEAVE_START = re.compile(
    r"(?m)^\s*5'\s+([ACGUN]+)\s+3'\s+Transcript:\s+(\S+):(\d+)-(\d+)\s+Slice Site:(\d+)\s*$"
)


def parse_cleaveland(path: Path, species: str) -> list[dict]:
    text = path.read_text(encoding="utf-8", errors="replace")
    starts = list(_CLEAVE_START.finditer(text))
    library = ""
    m_lib = re.search(r"(SRR\d+|DRR\d+|ERR\d+)", path.name, re.I)
    if m_lib:
        library = m_lib.group(1)
    rows = []
    rel = str(path)

    def field(block: str, pattern: str) -> str:
        found = re.search(pattern, block, re.I)
        return found.group(1).strip() if found else ""

    for idx, match in enumerate(starts):
        block_end = starts[idx + 1].start() if idx + 1 < len(starts) else len(text)
        block = text[match.start() : block_end]
        query = field(block, r"Query:\s*(\S+)")
        if not query:
            continue
        rows.append(
            {
                "species": species,
                "mirna_id": query,
                "target_id": match.group(2),
                "cleavage_position": match.group(5),
                "site_start": match.group(3),
                "site_end": match.group(4),
                "mfe_perfect": field(block, r"MFE of perfect match:\s*([-+\d.eE]+)"),
                "mfe_site": field(block, r"MFE of this site:\s*([-+\d.eE]+)"),
                "mfe_ratio": field(block, r"MFEratio:\s*([-+\d.eE]+)"),
                "allen_score": field(block, r"Allen et al\. score:\s*([-+\d.eE]+)"),
                "degradome_category": field(block, r"Degardome Category:\s*(\S+)"),
                "degradome_p_value": field(block, r"Degradome p-value:\s*([-+\d.eE]+)"),
                "experimental_library": library,
                "site_id": field(block, r"SiteID:\s*(\S+)"),
                "source_file": rel,
            }
        )
    return rows


def iter_targetgene_files(root: Path) -> list[Path]:
    folder = root / "GSM_info" / "Target_predict" / "Target_gene_info"
    files = sorted(
        p
        for p in folder.glob("*_targetGene.txt")
        if p.name.lower() != "all_species_targetgene.txt"
    )
    return files


def process_targetgene(
    path: Path,
    root: Path,
    seq_resolver: dict[str, str],
    writer: csv.DictWriter,
    audit: list[dict],
) -> int:
    species = species_from_filename(path.name, ("_targetGene.txt",))
    try:
        rel = str(path.relative_to(root))
    except ValueError:
        rel = path.name

    # Target_gene_info/ y psRNAtarget/ son hermanas bajo Target_predict/
    species_key = path.name.replace("_targetGene.txt", "")
    psrna_path = path.parent.parent / "psRNAtarget" / f"{species_key}_psRNAtarget.tsv"

    sites: dict[tuple[str, str], dict] = {}
    site_note = "sin psRNAtarget"
    if psrna_path.is_file():
        try:
            sites = load_psrnatarget_sites(psrna_path)
            site_note = f"psRNAtarget sitios={len(sites)}"
        except Exception as exc:  # noqa: BLE001
            site_note = f"error psRNAtarget: {exc}"

    written = 0
    skipped = 0
    try:
        for chunk in pd.read_csv(
            path,
            sep="\t",
            dtype=str,
            chunksize=CHUNK_SIZE,
            keep_default_na=False,
            encoding="utf-8-sig",
            on_bad_lines="warn",
        ):
            cols = set(chunk.columns)
            if "miRNA_gene_ID" not in cols or "targetgeneID" not in cols:
                audit.append(
                    {
                        "relative_path": rel,
                        "status": "unrecognized_targetgene_header",
                        "rows_emitted": 0,
                        "note": f"columnas={list(chunk.columns)}",
                    }
                )
                return 0
            for _, row in chunk.iterrows():
                mirna = clean(row.get("miRNA_gene_ID", ""))
                target = clean(row.get("targetgeneID", ""))
                if not mirna or not target:
                    skipped += 1
                    continue
                psrna = clean(row.get("psRNAtarget", ""))
                psrobot = clean(row.get("psRobot", ""))
                degradome = clean(row.get("Degradome", ""))
                evidence, label, label_source = evidence_and_label(psrna, psrobot, degradome)
                site = sites.get((mirna, target), {})
                # Si targetGene no trae score psRNA pero el TSV sí, rellenar.
                if not psrna and site.get("score"):
                    psrna = site["score"]
                    evidence, label, label_source = evidence_and_label(psrna, psrobot, degradome)
                writer.writerow(
                    {
                        "species": species,
                        "mirna_id": mirna,
                        "target_id": target,
                        "gene_id": gene_from_transcript(target),
                        "mirna_sequence": lookup_sequence(seq_resolver, mirna),
                        "psrnatarget_score": to_float_str(psrna),
                        "psrobot_score": to_float_str(psrobot),
                        "degradome_category": degradome,
                        "alignment_length": site.get("alignment_length", ""),
                        "site_start": site.get("site_start", ""),
                        "site_end": site.get("site_end", ""),
                        "label": label,
                        "label_source": label_source,
                        "evidence_type": evidence,
                        "source_file": rel,
                    }
                )
                written += 1
    except Exception as exc:  # noqa: BLE001
        audit.append(
            {
                "relative_path": rel,
                "status": "error",
                "rows_emitted": written,
                "note": str(exc),
            }
        )
        return written

    audit.append(
        {
            "relative_path": rel,
            "status": "targetgene_parsed",
            "rows_emitted": written,
            "note": f"{site_note}; skipped_empty_ids={skipped}",
        }
    )
    return written


def write_dicts(path: Path, fields: list[str], rows: Iterable[dict]) -> int:
    fh, writer = open_csv_gz(path, fields)
    n = 0
    with fh:
        for row in rows:
            writer.writerow({f: row.get(f, "") for f in fields})
            n += 1
    return n


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--input",
        default="FTP_download",
        help="Raíz FTP_download (o la carpeta interna con GSM_info/)",
    )
    parser.add_argument("--output", default="output/pmiren_dataset", help="Directorio de salida")
    parser.add_argument(
        "--species",
        action="append",
        default=None,
        help="Filtrar por especie (nombre con espacios o guiones bajos). Repetible.",
    )
    parser.add_argument(
        "--max-species",
        type=int,
        default=0,
        help="Limitar N especies (0 = todas). Útil para pruebas.",
    )
    parser.add_argument("--progress-every", type=int, default=10)
    parser.add_argument(
        "--skip-expression",
        action="store_true",
        help="No agregar resúmenes de expresión (más rápido).",
    )
    parser.add_argument(
        "--skip-degradome-logs",
        action="store_true",
        help="No parsear logs CleaveLand (solo usa la columna Degradome de targetGene).",
    )
    args = parser.parse_args()

    root = resolve_pmiren_root(Path(args.input))
    out = Path(args.output).expanduser().resolve()
    out.mkdir(parents=True, exist_ok=True)

    species_filter: Optional[set[str]] = None
    if args.species:
        species_filter = {s.replace("_", " ").strip().lower() for s in args.species}

    report: dict = {
        "input_root": str(root),
        "output_dir": str(out),
        "interaction_rows": 0,
        "interaction_by_label_source": {},
        "mirna_sequences": 0,
        "mirna_catalog_rows": 0,
        "expression_summary_rows": 0,
        "degradome_site_rows": 0,
        "warnings": [
            "label=1 solo con Degradome no vacío; predicciones computacionales quedan unlabeled.",
            "No se generan negativos sintéticos aquí (ausencia ≠ interacción negativa).",
            "Matrices de expresión se resumen (mean/max RPM); no se expanden a formato largo.",
            "Las secuencias de blanco/mRNA no vienen en este FTP; solo IDs de target.",
        ],
    }

    print(f"Raíz PmiREN: {root}", flush=True)
    print("Indexando secuencias maduras (*_mature.fa)...", flush=True)
    seq_index, seq_rows, fasta_report = index_mature_sequences(
        root / "miRNA_info", args.progress_every, species_filter
    )
    report["fasta"] = fasta_report
    report["mirna_sequences"] = write_dicts(out / "mirna_sequences.csv.gz", SEQ_FIELDS, seq_rows)
    print(f"Secuencias únicas indexadas: {len(seq_index)}", flush=True)

    # Catálogo compacto desde basicinfo.tsv (sin estructuras largas)
    catalog_rows: list[dict] = []
    basic_files = sorted((root / "miRNA_info").rglob("*_basicinfo.tsv"))
    for i, path in enumerate(basic_files, 1):
        species = species_from_filename(path.name, ("_basicinfo.tsv",))
        if species_filter and species.lower() not in species_filter:
            continue
        catalog_rows.extend(parse_basicinfo_tsv(path))
        if i % max(args.progress_every * 20, 1) == 0:
            print(f"[catalog] revisados={i}/{len(basic_files)} | filas={len(catalog_rows)}", flush=True)
    report["mirna_catalog_rows"] = write_dicts(
        out / "mirna_catalog.csv.gz", CATALOG_FIELDS, catalog_rows
    )
    # Completar índice de secuencias con Mature_Seq del catálogo si faltaba en FASTA
    for row in catalog_rows:
        mid, seq = row["mirna_id"], row["mature_sequence"]
        if mid and seq and mid not in seq_index:
            seq_index[mid] = seq

    seq_resolver = build_sequence_resolver(seq_index)
    report["sequence_resolver_keys"] = len(seq_resolver)

    audit: list[dict] = []
    interactions_path = out / "interactions.csv.gz"
    label_counter: Counter = Counter()
    fh, writer = open_csv_gz(interactions_path, INTERACTION_FIELDS)
    try:
        tg_files = iter_targetgene_files(root)
        if species_filter:
            tg_files = [
                p
                for p in tg_files
                if species_from_filename(p.name, ("_targetGene.txt",)).lower() in species_filter
            ]
        if args.max_species and args.max_species > 0:
            tg_files = tg_files[: args.max_species]

        print(f"Procesando {len(tg_files)} archivos targetGene...", flush=True)
        for i, path in enumerate(tg_files, 1):
            n = process_targetgene(path, root, seq_resolver, writer, audit)
            report["interaction_rows"] += n
            if i % args.progress_every == 0 or n == 0:
                print(
                    f"[targetGene] {i}/{len(tg_files)} | +{n} | total={report['interaction_rows']}",
                    flush=True,
                )
    finally:
        fh.close()

    # Contar label_source sin recargar todo en RAM: segunda pasada liviana
    with gzip.open(interactions_path, "rt", encoding="utf-8") as gz:
        reader = csv.DictReader(gz)
        for row in reader:
            label_counter[row.get("label_source") or ""] += 1
    report["interaction_by_label_source"] = dict(label_counter)

    # Expresión agregada (miRNA_info lib.exp preferido; compacto)
    expr_rows: list[dict] = []
    if not args.skip_expression:
        lib_files = sorted((root / "miRNA_info").rglob("*_mature.lib.exp.tsv"))
        if species_filter:
            lib_files = [
                p
                for p in lib_files
                if species_from_filename(p.name, ("_mature.lib.exp.tsv",)).lower()
                in species_filter
            ]
        if args.max_species and args.max_species > 0:
            # alinear aproximadamente con especies ya procesadas
            pass
        print(f"Resumiendo expresión ({len(lib_files)} matrices lib.exp)...", flush=True)
        for i, path in enumerate(lib_files, 1):
            species = species_from_filename(path.name, ("_mature.lib.exp.tsv",))
            try:
                expr_rows.extend(summarize_expression(path, species))
            except Exception as exc:  # noqa: BLE001
                audit.append(
                    {
                        "relative_path": str(path),
                        "status": "expression_error",
                        "rows_emitted": 0,
                        "note": str(exc),
                    }
                )
            if i % args.progress_every == 0:
                print(f"[expr] {i}/{len(lib_files)} | filas={len(expr_rows)}", flush=True)
    report["expression_summary_rows"] = write_dicts(
        out / "mirna_expression_summary.csv.gz", EXPRESSION_SUMMARY_FIELDS, expr_rows
    )

    # Degradome sites (features densas en tabla propia)
    deg_rows: list[dict] = []
    if not args.skip_degradome_logs:
        deg_dir = root / "GSM_info" / "Target_predict" / "Degradome"
        logs = sorted(deg_dir.glob("*.cleaveland.log")) + sorted(
            deg_dir.glob("*.cleaveland(1).log")
        )
        if species_filter:
            logs = [
                p
                for p in logs
                if species_from_filename(
                    p.name, (".cleaveland.log", ".cleaveland(1).log", "_cleaveland.log")
                ).lower()
                in species_filter
                or any(
                    species_from_filename(p.name, (".cleaveland.log",)).lower().startswith(s)
                    for s in species_filter
                )
            ]
        print(f"Parseando {len(logs)} logs CleaveLand...", flush=True)
        for i, path in enumerate(logs, 1):
            species = species_from_filename(
                path.name, (".cleaveland(1).log", ".cleaveland.log", "_cleaveland.log")
            )
            # Quitar sufijo _SRRxxxx si quedó pegado al nombre de especie
            species = re.sub(r"\s+SRR\d+$", "", species, flags=re.I).strip()
            try:
                parsed = parse_cleaveland(path, species)
                deg_rows.extend(parsed)
                audit.append(
                    {
                        "relative_path": str(path.relative_to(root)),
                        "status": "cleaveland_parsed",
                        "rows_emitted": len(parsed),
                        "note": "",
                    }
                )
            except Exception as exc:  # noqa: BLE001
                audit.append(
                    {
                        "relative_path": str(path.relative_to(root)),
                        "status": "cleaveland_error",
                        "rows_emitted": 0,
                        "note": str(exc),
                    }
                )
            if i % args.progress_every == 0:
                print(f"[cleaveland] {i}/{len(logs)} | sitios={len(deg_rows)}", flush=True)
    report["degradome_site_rows"] = write_dicts(
        out / "degradome_sites.csv.gz", DEGRADOME_FIELDS, deg_rows
    )

    audit_path = out / "audit_files.csv"
    pd.DataFrame(audit).to_csv(audit_path, index=False, encoding="utf-8-sig")
    with (out / "build_report.json").open("w", encoding="utf-8") as f:
        json.dump(report, f, ensure_ascii=False, indent=2)

    print("\nListo. Dataset compacto para pares miRNA–blanco (aún sin negativos sintéticos).", flush=True)
    print(json.dumps(report, ensure_ascii=False, indent=2))
    print(f"Interacciones: {interactions_path}")
    print(f"Auditoría: {audit_path}")


if __name__ == "__main__":
    main()
