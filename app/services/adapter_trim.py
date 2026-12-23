"""Recorte de adaptador 3' con Cutadapt.

La secuencia del adaptador se lee de data/adapters/illumina_truseq_smallrna_3p.fa
para poder cambiarla sin editar código.
Compatible con Cutadapt 4 (max_error_rate) y Cutadapt 5 (max_errors).
"""
from __future__ import annotations

import re
import subprocess
import sys
from dataclasses import dataclass, field
from pathlib import Path
from typing import Optional

from app.core.config import ADAPTER_FASTA, ADAPTER_MAX_ERROR_RATE, ADAPTER_MIN_OVERLAP

# Respaldo solo si el archivo de adaptador no existe todavía
_ADAPTER_FALLBACK = "TGGAATTCTCGGGTGCCAAGG"


def load_adapter_sequence(path: Path | None = None) -> str:
    """Lee la primera secuencia del FASTA de adaptador. Se relee en cada llamada."""
    fasta = Path(path) if path else ADAPTER_FASTA
    if not fasta.exists():
        return _ADAPTER_FALLBACK
    seq_parts = []
    with open(fasta, "r", encoding="utf-8") as fh:
        for line in fh:
            line = line.strip()
            if not line or line.startswith(">"):
                if seq_parts:
                    break
                continue
            seq_parts.append(line.upper().replace("U", "T"))
    seq = "".join(seq_parts)
    if not seq or any(c not in "ACGTN" for c in seq):
        raise ValueError(f"Adaptador inválido en {fasta}")
    return seq


# Nombre histórico usado por inputs_service
ADAPTER_ILLUMINA_SMALLRNA_3P = load_adapter_sequence()


@dataclass
class TrimStats:
    total_reads: int = 0
    adapter_detected: int = 0
    trimmed: int = 0
    discarded_too_short: int = 0
    discarded_too_long: int = 0
    passed_qc: int = 0
    lengths_before: list = field(default_factory=list)
    lengths_after: list = field(default_factory=list)
    cutadapt_backend: str = "fallback"
    adapter_used: str = ""

    def as_dict(self) -> dict:
        def _dist(vals: list) -> dict:
            if not vals:
                return {}
            vals = sorted(vals)
            return {
                "n": len(vals),
                "min": vals[0],
                "max": vals[-1],
                "median": vals[len(vals) // 2],
            }

        return {
            "total_reads": self.total_reads,
            "adapter_detected": self.adapter_detected,
            "trimmed": self.trimmed,
            "discarded_too_short": self.discarded_too_short,
            "discarded_too_long": self.discarded_too_long,
            "passed_qc": self.passed_qc,
            "length_before": _dist(self.lengths_before),
            "length_after": _dist(self.lengths_after),
            "cutadapt_backend": self.cutadapt_backend,
            "adapter_used": self.adapter_used or load_adapter_sequence(),
        }


def _hamming(a: str, b: str) -> int:
    return sum(x != y for x, y in zip(a, b))


def _best_3p_match(
    sequence: str,
    adapter: str,
    max_error_rate: float = 0.1,
    min_overlap: int = 6,
) -> Optional[tuple[int, int, float]]:
    seq = sequence.upper().replace("U", "T")
    ada = adapter.upper().replace("U", "T")
    n, m = len(seq), len(ada)
    best = None

    for overlap in range(min_overlap, min(n, m) + 1):
        read_part = seq[n - overlap : n]
        ada_part = ada[:overlap]
        errors = _hamming(read_part, ada_part)
        max_err = int(max_error_rate * overlap)
        if errors <= max_err:
            cand = (errors, -overlap, n - overlap)
            if best is None or cand < best:
                best = cand

    if m <= n:
        max_err_full = int(max_error_rate * m)
        for start in range(0, n - m + 1):
            errors = _hamming(seq[start : start + m], ada)
            if errors <= max_err_full:
                cand = (errors, -m, start)
                if best is None or cand < best or (cand[0] == best[0] and cand[2] > best[2]):
                    best = cand

    if best is None:
        return None
    errors, neg_ov, start = best
    return start, -neg_ov, float(errors)


def _make_back_adapter(adapter: str, max_error_rate: float, min_overlap: int):
    from cutadapt.adapters import BackAdapter

    try:
        return BackAdapter(adapter, max_errors=max_error_rate, min_overlap=min_overlap)
    except TypeError:
        return BackAdapter(adapter, max_error_rate=max_error_rate, min_overlap=min_overlap)


def _trim_with_cutadapt_api(
    sequence: str,
    adapter: str,
    max_error_rate: float,
    min_overlap: int,
) -> tuple[str, bool, str]:
    try:
        ada = _make_back_adapter(adapter, max_error_rate, min_overlap)
    except Exception:
        return sequence, False, "fallback"

    try:
        match = ada.match_to(sequence.upper().replace("U", "T"))
        if match is None:
            return sequence, False, "cutadapt"
        if hasattr(match, "trimmed"):
            trimmed = match.trimmed()
            if isinstance(trimmed, tuple):
                trimmed = trimmed[0]
            return str(trimmed), True, "cutadapt"
        rstart = getattr(match, "rstart", None)
        if rstart is None:
            return sequence, False, "cutadapt"
        return sequence[: int(rstart)], True, "cutadapt"
    except Exception:
        return sequence, False, "fallback"


def trim_3prime_adapter(
    sequence: str,
    adapter: str | None = None,
    max_error_rate: float = ADAPTER_MAX_ERROR_RATE,
    min_overlap: int = ADAPTER_MIN_OVERLAP,
    prefer_cutadapt: bool = True,
) -> tuple[str, bool, str]:
    if not sequence:
        return sequence, False, "none"
    seq = sequence.upper().replace("U", "T")
    ada = (adapter or load_adapter_sequence()).upper().replace("U", "T")

    if prefer_cutadapt:
        trimmed, detected, backend = _trim_with_cutadapt_api(
            seq, ada, max_error_rate, min_overlap
        )
        if backend == "cutadapt":
            return trimmed, detected, backend

    hit = _best_3p_match(seq, ada, max_error_rate=max_error_rate, min_overlap=min_overlap)
    if hit is None:
        return seq, False, "fallback"
    start, _overlap, _errors = hit
    if start < 1:
        return seq, True, "fallback"
    return seq[:start], True, "fallback"


def trim_and_filter(
    sequence: str,
    min_len: int = 16,
    max_len: int = 30,
    adapter: str | None = None,
    max_error_rate: float = ADAPTER_MAX_ERROR_RATE,
    min_overlap: int = ADAPTER_MIN_OVERLAP,
    stats: Optional[TrimStats] = None,
) -> tuple[Optional[str], dict]:
    ada = adapter or load_adapter_sequence()
    original = (sequence or "").upper().replace("U", "T").replace("N", "")
    info = {
        "original_length": len(original),
        "trimmed_length": len(original),
        "adapter_detected": False,
        "discard_reason": None,
        "backend": "none",
        "sequence_original": original,
    }
    if stats is not None:
        stats.total_reads += 1
        stats.lengths_before.append(len(original))
        stats.adapter_used = ada

    trimmed, detected, backend = trim_3prime_adapter(
        original,
        adapter=ada,
        max_error_rate=max_error_rate,
        min_overlap=min_overlap,
    )
    info["adapter_detected"] = detected
    info["backend"] = backend
    info["trimmed_length"] = len(trimmed)
    if stats is not None:
        stats.cutadapt_backend = backend
        if detected:
            stats.adapter_detected += 1
            if len(trimmed) != len(original):
                stats.trimmed += 1
        stats.lengths_after.append(len(trimmed))

    if len(trimmed) < min_len:
        info["discard_reason"] = "too_short"
        if stats is not None:
            stats.discarded_too_short += 1
        return None, info
    if len(trimmed) > max_len:
        info["discard_reason"] = "too_long"
        if stats is not None:
            stats.discarded_too_long += 1
        return None, info

    if stats is not None:
        stats.passed_qc += 1
    info["sequence_trimmed"] = trimmed
    return trimmed, info


def _parse_cutadapt_report(report: str) -> dict:
    def _num(pattern: str):
        match = re.search(pattern, report)
        if not match:
            return None
        return int(match.group(1).replace(",", ""))

    def _pct(pattern: str):
        match = re.search(pattern, report)
        if not match:
            return None
        return float(match.group(1))

    return {
        "total_reads_processed": _num(r"Total reads processed:\s+([\d,]+)"),
        "reads_with_adapters": _num(r"Reads with adapters:\s+([\d,]+)"),
        "reads_with_adapters_pct": _pct(r"Reads with adapters:\s+[\d,]+\s+\(([\d.]+)%\)"),
        "reads_written": _num(r"Reads written \(passing filters\):\s+([\d,]+)"),
        "reads_written_pct": _pct(r"Reads written \(passing filters\):\s+[\d,]+\s+\(([\d.]+)%\)"),
        "too_short": _num(r"Reads that were too short:\s+([\d,]+)"),
        "too_long": _num(r"Reads that were too long:\s+([\d,]+)"),
        "total_bp_processed": _num(r"Total basepairs processed:\s+([\d,]+)"),
        "total_bp_written": _num(r"Total written \(filtered\):\s+([\d,]+)"),
    }


def run_cutadapt_file(
    input_path: Path,
    output_path: Path,
    report_path: Path,
    min_len: int,
    max_len: int,
    adapter: str | None = None,
) -> dict:
    """
    Ejecuta Cutadapt sobre el archivo completo y guarda el informe.
    Lanza RuntimeError si Cutadapt no está disponible o termina con error.
    """
    ada = adapter or load_adapter_sequence()
    output_path.parent.mkdir(parents=True, exist_ok=True)
    cmd = [
        sys.executable,
        "-m",
        "cutadapt",
        "-a",
        ada,
        "-e",
        str(ADAPTER_MAX_ERROR_RATE),
        "-O",
        str(ADAPTER_MIN_OVERLAP),
        "-m",
        str(min_len),
        "-M",
        str(max_len),
        "-o",
        str(output_path),
        str(input_path),
    ]
    try:
        completed = subprocess.run(
            cmd,
            capture_output=True,
            text=True,
            encoding="utf-8",
            errors="replace",
            check=False,
        )
    except FileNotFoundError as exc:
        raise RuntimeError("Cutadapt no está instalado.") from exc

    report = (completed.stdout or "") + ("\n" + completed.stderr if completed.stderr else "")
    report_path.write_text(report, encoding="utf-8")
    if completed.returncode != 0:
        raise RuntimeError(
            f"Cutadapt terminó con código {completed.returncode}: {completed.stderr[-500:]}"
        )
    stats = _parse_cutadapt_report(report)
    stats["adapter_used"] = ada
    stats["adapter_file"] = str(ADAPTER_FASTA)
    stats["backend"] = "cutadapt"
    stats["report_path"] = str(report_path)
    stats["trimmed_path"] = str(output_path)
    stats["command"] = " ".join(cmd)
    return stats
