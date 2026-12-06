"""Flag culturomics assemblies from already-fetched NCBI values."""

from __future__ import annotations

from dataclasses import dataclass


@dataclass(frozen=True)
class QcThresholds:
    min_completeness: float = 90.0
    max_contamination: float = 5.0
    max_contigs: int = 500
    min_n50: int = 10_000


def _as_float(value: object) -> float | None:
    if value is None or value == "":
        return None
    return float(value)


def _as_int(value: object) -> int | None:
    if value is None or value == "":
        return None
    return int(float(value))


def _as_bool(value: object) -> bool | None:
    if value is None or value == "":
        return None
    if isinstance(value, bool):
        return value
    text = str(value).strip().lower()
    if text in {"1", "true", "yes", "y"}:
        return True
    if text in {"0", "false", "no", "n"}:
        return False
    return None


def poor_quality_reasons(row: dict[str, object], thresholds: QcThresholds | None = None) -> list[str]:
    """Return reason codes. Missing measurements are not treated as failures."""
    limits = thresholds or QcThresholds()
    reasons: list[str] = []
    completeness = _as_float(row.get("checkm_completeness"))
    contamination = _as_float(row.get("checkm_contamination"))
    n_contigs = _as_int(row.get("n_contigs"))
    n50 = _as_int(row.get("contig_n50"))
    if completeness is not None and completeness < limits.min_completeness:
        reasons.append(
            f"completeness_below_{limits.min_completeness:g}"
        )
    if contamination is not None and contamination > limits.max_contamination:
        reasons.append(f"contamination_above_{limits.max_contamination:g}")
    if n_contigs is not None and n_contigs > limits.max_contigs:
        reasons.append(f"contigs_above_{limits.max_contigs}")
    if n50 is not None and n50 < limits.min_n50:
        reasons.append(f"n50_below_{limits.min_n50}")
    if _as_bool(row.get("excluded_from_refseq")) is True:
        reasons.append("excluded_from_refseq")
    anomalies = str(row.get("anomalies") or "").strip()
    if anomalies:
        reasons.append("ncbi_anomaly")
    found = _as_bool(row.get("rrna_16s_found"))
    if found is False:
        reasons.append("no_16s_found")
    rrna_length = _as_int(row.get("rrna_16s_length"))
    if rrna_length is not None and rrna_length < 1000:
        reasons.append("rrna_16s_shorter_than_1000")
    mismatch = _as_bool(row.get("taxonomy_mismatch"))
    if mismatch is True:
        reasons.append("taxonomy_mismatch")
    return reasons
