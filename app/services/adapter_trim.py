"""Recorte de adaptadores 3' con tolerancia a errores (Cutadapt o fallback).

Adaptador por defecto: Illumina TruSeq Small RNA 3' (RA3).
No se inventan secuencias de adaptador distintas del protocolo.
"""
from __future__ import annotations

from dataclasses import dataclass, field
from typing import Optional

# Illumina TruSeq Small RNA 3' adapter (RA3) — protocolo real
ADAPTER_ILLUMINA_SMALLRNA_3P = "TGGAATTCTCGGGTGCCAAGG"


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
    adapter_used: str = ADAPTER_ILLUMINA_SMALLRNA_3P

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
            "adapter_used": self.adapter_used,
        }


def _hamming(a: str, b: str) -> int:
    return sum(x != y for x, y in zip(a, b))


def _best_3p_match(
    sequence: str,
    adapter: str,
    max_error_rate: float = 0.1,
    min_overlap: int = 6,
) -> Optional[tuple[int, int, float]]:
    """
    Busca el adaptador en el extremo 3' (o parcial al final).
    Retorna (start_in_read, overlap, errors) o None.
    """
    seq = sequence.upper().replace("U", "T")
    ada = adapter.upper().replace("U", "T")
    n, m = len(seq), len(ada)
    best = None  # (errors, -overlap, start)

    # Solapamientos desde min_overlap hasta min(n, m)
    for overlap in range(min_overlap, min(n, m) + 1):
        # Adaptador alineado al final del read: read[-overlap:] vs adapter[:overlap]
        read_part = seq[n - overlap : n]
        ada_part = ada[:overlap]
        errors = _hamming(read_part, ada_part)
        max_err = int(max_error_rate * overlap)
        if errors <= max_err:
            cand = (errors, -overlap, n - overlap)
            if best is None or cand < best:
                best = cand

    # También coincidencia interna completa (adaptador embebido)
    if m <= n:
        max_err_full = int(max_error_rate * m)
        for start in range(0, n - m + 1):
            errors = _hamming(seq[start : start + m], ada)
            if errors <= max_err_full:
                # Preferir el más 3' (mayor start) entre iguales
                cand = (errors, -m, start)
                if best is None or cand < best or (cand[0] == best[0] and cand[2] > best[2]):
                    best = cand

    if best is None:
        return None
    errors, neg_ov, start = best
    return start, -neg_ov, float(errors)


def _trim_with_cutadapt_api(
    sequence: str,
    adapter: str,
    max_error_rate: float,
    min_overlap: int,
) -> tuple[str, bool, str]:
    """Intenta usar la API de cutadapt; si falla, indica fallback."""
    try:
        from cutadapt.adapters import BackAdapter
        from cutadapt.align import AlignInfo  # noqa: F401
    except Exception:
        return sequence, False, "fallback"

    try:
        # BackAdapter = 3' adapter
        ada = BackAdapter(
            adapter,
            max_error_rate=max_error_rate,
            min_overlap=min_overlap,
        )
        # cutadapt >=4: match_to
        match = ada.match_to(sequence.upper().replace("U", "T"))
        if match is None:
            return sequence, False, "cutadapt"
        # match.rstart / match.astart según versión
        rstart = getattr(match, "rstart", None)
        if rstart is None:
            rstart = getattr(match, "start", None)
        if rstart is None:
            return sequence, False, "cutadapt"
        trimmed = sequence[: int(rstart)]
        return trimmed, True, "cutadapt"
    except Exception:
        return sequence, False, "fallback"


def trim_3prime_adapter(
    sequence: str,
    adapter: str = ADAPTER_ILLUMINA_SMALLRNA_3P,
    max_error_rate: float = 0.1,
    min_overlap: int = 6,
    prefer_cutadapt: bool = True,
) -> tuple[str, bool, str]:
    """
    Recorta adaptador 3'. Retorna (secuencia, adapter_detected, backend).
    Conserva la secuencia original si no hay match.
    """
    if not sequence:
        return sequence, False, "none"
    seq = sequence.upper().replace("U", "T")
    ada = (adapter or ADAPTER_ILLUMINA_SMALLRNA_3P).upper().replace("U", "T")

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
    adapter: str = ADAPTER_ILLUMINA_SMALLRNA_3P,
    max_error_rate: float = 0.1,
    min_overlap: int = 6,
    stats: Optional[TrimStats] = None,
) -> tuple[Optional[str], dict]:
    """
    Recorta + filtra por longitud.
    Retorna (seq_limpia|None, info).
    """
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
        stats.adapter_used = adapter

    trimmed, detected, backend = trim_3prime_adapter(
        original,
        adapter=adapter,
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
