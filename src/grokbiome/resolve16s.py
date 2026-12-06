"""Estimate how much of a 16S sample is assigned only after culturomics references are added."""

from __future__ import annotations

from collections import defaultdict

from grokbiome.classify16s import (
    Placement,
    Reference16S,
    classify_sequences,
    detect_platform,
    region_name,
)
from grokbiome.parsers import SequenceRecord, mean_phred
from grokbiome.thresholds import ChemistryThresholds, chemistry_thresholds


def _species_level(placement: Placement) -> bool:
    return placement.species is not None and not placement.ambiguous


def _resolved_species(before: Placement, after: Placement) -> bool:
    return (not _species_level(before)) and _species_level(after) and after.source == "culturomics"


def _resolved_genus(before: Placement, after: Placement) -> bool:
    before_genus = before.genus is not None
    return (not before_genus) and after.genus is not None and after.source == "culturomics"


def _fraction(numerator: float, denominator: float) -> float | None:
    if denominator <= 0:
        return None
    return numerator / denominator


def resolve_16s(
    records: list[SequenceRecord],
    baseline: list[Reference16S],
    culturomics: list[Reference16S],
    *,
    platform: str | None = None,
    chemistry: str | None = None,
    region: str | None = None,
    baseline_name: str,
    baseline_version: str,
) -> dict:
    """Classify twice. Counts come only from the aligner, never from a language model."""
    lengths = [len(record.sequence) for record in records]
    phred = mean_phred(records)
    detected_platform, detected_chemistry, detect_note = detect_platform(lengths, phred)
    platform_name = platform or detected_platform
    chemistry_name = chemistry or detected_chemistry
    thresholds: ChemistryThresholds = chemistry_thresholds(chemistry_name)
    median_length = sorted(lengths)[len(lengths) // 2] if lengths else 0
    queries = [record.sequence for record in records]
    before = classify_sequences(queries, baseline, thresholds)
    after = classify_sequences(queries, [*baseline, *culturomics], thresholds)
    total_reads = 0.0
    resolved_species_reads = 0.0
    resolved_genus_reads = 0.0
    culturomics_reads = 0.0
    resolved_species_asvs = 0
    resolved_genus_asvs = 0
    species_gain: dict[str, dict[str, float]] = defaultdict(lambda: {"reads": 0.0, "asvs": 0.0})
    genus_gain: dict[str, dict[str, float]] = defaultdict(lambda: {"reads": 0.0, "asvs": 0.0})
    per_sequence = []
    for record, left, right in zip(records, before, after, strict=True):
        count = float(record.count)
        total_reads += count
        species_resolved = _resolved_species(left, right)
        genus_resolved = _resolved_genus(left, right)
        if species_resolved:
            resolved_species_reads += count
            resolved_species_asvs += 1
            species_gain[right.species or "unknown"]["reads"] += count
            species_gain[right.species or "unknown"]["asvs"] += 1
        if genus_resolved:
            resolved_genus_reads += count
            resolved_genus_asvs += 1
            genus_gain[right.genus or "unknown"]["reads"] += count
            genus_gain[right.genus or "unknown"]["asvs"] += 1
        if _species_level(right) and right.source == "culturomics":
            culturomics_reads += count
        per_sequence.append(
            {
                "id": record.seq_id,
                "count": count,
                "baseline_species": left.species,
                "baseline_genus": left.genus,
                "baseline_identity": left.identity,
                "baseline_ambiguous": left.ambiguous,
                "combined_species": right.species,
                "combined_genus": right.genus,
                "combined_identity": right.identity,
                "combined_source": right.source,
                "combined_ambiguous": right.ambiguous,
                "ties": list(right.ties),
                "passes_strict_9865": right.passes_strict_9865,
                "resolved_by_culturomics_species": species_resolved,
                "resolved_by_culturomics_genus": genus_resolved,
            }
        )
    n_seq = float(len(records))
    return {
        "mode": "16s",
        "platform": platform_name,
        "chemistry": thresholds.name,
        "platform_detection": detect_note if platform is None else "set by caller",
        "region": region_name(median_length, region),
        "thresholds": {
            "species_identity": thresholds.species_identity,
            "genus_identity": thresholds.genus_identity,
            "min_aligned_bp": thresholds.min_aligned_bp,
            "strict_species_identity": 0.9865,
            "ambiguity_margin": 0.005,
            "em": thresholds.use_em,
            "identity_definition": "semi-global overlap identity of the query against the reference",
        },
        "baseline": {"name": baseline_name, "version": baseline_version, "n_references": len(baseline)},
        "culturomics_references": len(culturomics),
        "n_sequences": len(records),
        "n_reads": total_reads,
        "culturomics_abundance": {
            "fraction_of_reads": _fraction(culturomics_reads, total_reads),
            "reads": culturomics_reads,
            "note": "Share of reads whose combined classification is a culturomics species.",
        },
        "resolved_by_culturomics": {
            "species": {
                "fraction_of_reads": _fraction(resolved_species_reads, total_reads),
                "fraction_of_sequences": _fraction(resolved_species_asvs, n_seq),
                "reads": resolved_species_reads,
                "sequences": resolved_species_asvs,
                "by_taxon": [
                    {"name": name, "reads": values["reads"], "sequences": values["asvs"]}
                    for name, values in sorted(species_gain.items(), key=lambda item: -item[1]["reads"])
                ],
            },
            "genus": {
                "fraction_of_reads": _fraction(resolved_genus_reads, total_reads),
                "fraction_of_sequences": _fraction(resolved_genus_asvs, n_seq),
                "reads": resolved_genus_reads,
                "sequences": resolved_genus_asvs,
                "by_taxon": [
                    {"name": name, "reads": values["reads"], "sequences": values["asvs"]}
                    for name, values in sorted(genus_gain.items(), key=lambda item: -item[1]["reads"])
                ],
            },
            "definition": (
                "A sequence is resolved at species level when the baseline reference assigns no species "
                "(unassigned, genus-only, or an ambiguous tie) and baseline-plus-culturomics assigns a "
                "culturomics species. Genus resolution requires no genus call on the baseline and a "
                "culturomics genus afterwards."
            ),
        },
        "sequences": per_sequence,
    }
