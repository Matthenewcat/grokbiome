"""Place 16S sequences on a reference set.

Species calls use an operational identity threshold. Illumina amplicons are scored
only on the aligned overlap, which is the amplified region, and ties are left
unassigned at species rank. Nanopore reads can be reweighted with a short EM step.
"""

from __future__ import annotations

import statistics
from dataclasses import dataclass, field

from grokbiome.align import clean_sequence, kmer_containment, kmers_of, sequence_identity
from grokbiome.names import genus_of
from grokbiome.thresholds import (
    AMBIGUITY_MARGIN,
    RELATIVE_IDENTITY_WINDOW,
    SPECIES_16S_IDENTITY,
    ChemistryThresholds,
)


@dataclass(frozen=True)
class Reference16S:
    seq_id: str
    sequence: str
    species: str
    genus: str
    source: str
    accession: str | None = None
    kmers: frozenset[str] = field(default_factory=frozenset)

    @staticmethod
    def build(seq_id: str, sequence: str, species: str, source: str, accession: str | None = None) -> Reference16S:
        cleaned = clean_sequence(sequence)
        genus = genus_of(species) or species.split()[0]
        return Reference16S(seq_id, cleaned, species, genus, source, accession, frozenset(kmers_of(cleaned)))


@dataclass(frozen=True)
class Placement:
    species: str | None
    genus: str | None
    identity: float | None
    aligned_bp: int
    source: str | None
    accession: str | None
    ambiguous: bool
    ties: tuple[str, ...]
    passes_strict_9865: bool
    hits: tuple[tuple[int, float, int], ...]


def region_name(median_length: float, override: str | None = None) -> str:
    if override:
        return override
    if median_length >= 1000:
        return "near-full-length"
    if 360 <= median_length <= 520:
        return "likely-V3-V4"
    if 200 <= median_length < 360:
        return "likely-V4"
    if median_length > 520:
        return "long-amplicon"
    return "short-amplicon-unspecified"


def detect_platform(lengths: list[int], mean_phred: float | None = None) -> tuple[str, str, str]:
    if not lengths:
        return "illumina", "illumina", "no sequences"
    median = statistics.median(lengths)
    if median >= 900:
        if mean_phred is not None and mean_phred < 12:
            return "nanopore", "r9.4.1", "median length >= 900 and mean Phred < 12"
        return "nanopore", "r10.4.1", "median length >= 900; chemistry defaults to R10.4.1"
    return "illumina", "illumina", "median length < 900"


def _score(query: str, references: list[Reference16S], top: int = 5) -> list[tuple[int, float, int]]:
    cleaned = clean_sequence(query)
    if not cleaned:
        return []
    ranked = sorted(
        ((kmer_containment(cleaned, reference.kmers), index) for index, reference in enumerate(references)),
        reverse=True,
    )
    chosen = [index for containment, index in ranked if containment > 0][:top]
    if not chosen and references:
        chosen = [index for _, index in ranked[:1]]
    scored: list[tuple[int, float, int]] = []
    for index in chosen:
        identity, _matches, aligned = sequence_identity(cleaned, references[index].sequence)
        scored.append((index, identity, aligned))
    scored.sort(key=lambda item: item[1], reverse=True)
    return scored


def _call_from_hits(
    hits: list[tuple[int, float, int]],
    references: list[Reference16S],
    thresholds: ChemistryThresholds,
) -> Placement:
    eligible = [hit for hit in hits if hit[2] >= thresholds.min_aligned_bp]
    if not eligible:
        return Placement(None, None, None, 0, None, None, False, (), False, tuple(hits))
    best_index, best_identity, best_aligned = eligible[0]
    species_hits = [hit for hit in eligible if hit[1] >= thresholds.species_identity]
    passes = best_identity >= SPECIES_16S_IDENTITY
    if len(species_hits) >= 2 and abs(species_hits[0][1] - species_hits[1][1]) <= AMBIGUITY_MARGIN:
        tied = [hit for hit in species_hits if abs(hit[1] - best_identity) <= AMBIGUITY_MARGIN]
        names = tuple(dict.fromkeys(references[hit[0]].species for hit in tied))
        genera = {references[hit[0]].genus for hit in tied}
        sources = {references[hit[0]].source for hit in tied}
        genus = next(iter(genera)) if len(genera) == 1 else None
        source = next(iter(sources)) if len(sources) == 1 else None
        return Placement(None, genus, best_identity, best_aligned, source, None, True, names, passes, tuple(hits))
    reference = references[best_index]
    if best_identity >= thresholds.species_identity:
        return Placement(
            reference.species,
            reference.genus,
            best_identity,
            best_aligned,
            reference.source,
            reference.accession,
            False,
            (),
            passes,
            tuple(hits),
        )
    if best_identity >= thresholds.genus_identity:
        return Placement(
            None,
            reference.genus,
            best_identity,
            best_aligned,
            reference.source,
            reference.accession,
            False,
            (),
            False,
            tuple(hits),
        )
    return Placement(None, None, best_identity, best_aligned, None, None, False, (), False, tuple(hits))


def classify_sequences(
    queries: list[str],
    references: list[Reference16S],
    thresholds: ChemistryThresholds,
) -> list[Placement]:
    scored = [_score(query, references) for query in queries]
    if not thresholds.use_em:
        return [_call_from_hits(hits, references, thresholds) for hits in scored]
    return _em_place(scored, references, thresholds)


def _em_place(
    scored: list[list[tuple[int, float, int]]],
    references: list[Reference16S],
    thresholds: ChemistryThresholds,
    iterations: int = 8,
) -> list[Placement]:
    """Emu-like reweighting: P(read|reference) is identity**8 above the genus floor."""
    floor = thresholds.genus_identity
    active: list[list[tuple[int, float, int]]] = []
    for hits in scored:
        active.append([hit for hit in hits if hit[1] >= floor and hit[2] >= thresholds.min_aligned_bp])
    indices = sorted({hit[0] for hits in active for hit in hits})
    if not indices:
        return [_call_from_hits(hits, references, thresholds) for hits in scored]
    abundance = {index: 1.0 for index in indices}
    for _ in range(iterations):
        expected = {index: 0.0 for index in indices}
        for hits in active:
            weights = [(hit[0], abundance[hit[0]] * (hit[1] ** 8)) for hit in hits]
            total = sum(weight for _, weight in weights)
            if total <= 0:
                continue
            for index, weight in weights:
                expected[index] += weight / total
        normalizer = sum(expected.values()) or 1.0
        abundance = {index: expected[index] / normalizer for index in indices}
    placements: list[Placement] = []
    for hits, kept in zip(scored, active, strict=True):
        if not kept:
            placements.append(_call_from_hits(hits, references, thresholds))
            continue
        best = max(kept, key=lambda hit: abundance[hit[0]] * (hit[1] ** 8))
        ordered = sorted(kept, key=lambda hit: abundance[hit[0]] * (hit[1] ** 8), reverse=True)
        # Preserve near-ties on the original identity so ambiguous species stay flagged.
        identity_order = sorted(kept, key=lambda hit: hit[1], reverse=True)
        if (
            len(identity_order) >= 2
            and identity_order[0][1] >= thresholds.species_identity
            and abs(identity_order[0][1] - identity_order[1][1]) <= AMBIGUITY_MARGIN
        ):
            placements.append(_call_from_hits(identity_order, references, thresholds))
            continue
        reference = references[best[0]]
        if best[1] >= thresholds.species_identity:
            placements.append(
                Placement(
                    reference.species,
                    reference.genus,
                    best[1],
                    best[2],
                    reference.source,
                    reference.accession,
                    False,
                    (),
                    best[1] >= SPECIES_16S_IDENTITY,
                    tuple(ordered),
                )
            )
        elif best[1] >= thresholds.genus_identity:
            placements.append(
                Placement(None, reference.genus, best[1], best[2], reference.source, reference.accession, False, (), False, tuple(ordered))
            )
        else:
            placements.append(Placement(None, None, best[1], best[2], None, None, False, (), False, tuple(ordered)))
    return placements


def assign_within_top_window(
    hits: list[tuple[float, int, str | None, str | None]],
    *,
    species_floor: float,
    genus_floor: float,
    min_aligned_bp: int,
    window: float = RELATIVE_IDENTITY_WINDOW,
) -> dict[str, object]:
    """Assign a read from alignment hits using a relative identity window.

    Each hit is ``(identity, aligned_bp, species or None, source)``. A named
    species is accepted when its identity is at least ``species_floor`` and within
    ``window`` of the top alignment, and no other species name shares that window.
    """
    kept = [hit for hit in hits if hit[1] >= min_aligned_bp]
    if not kept:
        return {
            "species": None,
            "genus": None,
            "source": None,
            "identity": None,
            "aligned_bp": 0,
            "ambiguous": False,
            "ties": (),
        }
    kept.sort(key=lambda hit: hit[0], reverse=True)
    top_identity = kept[0][0]
    named = [
        hit
        for hit in kept
        if hit[2] and top_identity - hit[0] <= window and hit[0] >= species_floor
    ]
    species_order: list[str] = []
    for hit in named:
        if hit[2] not in species_order:
            species_order.append(hit[2])
    if len(species_order) == 1:
        winner = named[0]
        return {
            "species": winner[2],
            "genus": genus_of(winner[2] or ""),
            "source": winner[3],
            "identity": winner[0],
            "aligned_bp": winner[1],
            "ambiguous": False,
            "ties": (),
        }
    if len(species_order) > 1:
        genera = {genus_of(name or "") for name in species_order}
        genera.discard(None)
        return {
            "species": None,
            "genus": next(iter(genera)) if len(genera) == 1 else None,
            "source": None,
            "identity": top_identity,
            "aligned_bp": kept[0][1],
            "ambiguous": True,
            "ties": tuple(species_order),
        }
    genus_hits = [hit for hit in kept if hit[2] and hit[0] >= genus_floor]
    genus = genus_of(genus_hits[0][2] or "") if genus_hits else None
    return {
        "species": None,
        "genus": genus,
        "source": genus_hits[0][3] if genus_hits and genus else None,
        "identity": top_identity,
        "aligned_bp": kept[0][1],
        "ambiguous": False,
        "ties": (),
    }


def em_assign_identities(
    per_read: list[list[tuple[str, float, int, str | None, str | None]]],
    *,
    species_floor: float,
    genus_floor: float,
    min_aligned_bp: int,
    window: float = RELATIVE_IDENTITY_WINDOW,
    iterations: int = 8,
    power: int = 8,
) -> tuple[list[dict[str, object]], list[dict[str, float]]]:
    """Emu-style EM over alignment candidates, then the same relative window.

    Likelihood of a candidate is ``identity ** power``. A read is still left
    unassigned at species rank when two species names sit inside the window of
    the top identity, so the EM step cannot break a near tie.
    """
    filtered: list[list[tuple[str, float, int, str | None, str | None]]] = []
    for hits in per_read:
        filtered.append(
            [
                hit
                for hit in hits
                if hit[2] >= min_aligned_bp and hit[1] >= genus_floor and hit[3]
            ]
        )
    keys = sorted({hit[0] for hits in filtered for hit in hits})
    abundance = {key: 1.0 for key in keys}
    for _ in range(iterations):
        expected = {key: 0.0 for key in keys}
        for hits in filtered:
            weights = [(hit[0], abundance[hit[0]] * (hit[1] ** power)) for hit in hits]
            total = sum(weight for _, weight in weights)
            if total <= 0:
                continue
            for key, weight in weights:
                expected[key] += weight / total
        normalizer = sum(expected.values()) or 1.0
        abundance = {key: expected[key] / normalizer for key in keys}
    calls: list[dict[str, object]] = []
    soft: list[dict[str, float]] = []
    for hits in filtered:
        identity_view = [(hit[1], hit[2], hit[3], hit[4]) for hit in hits]
        base = assign_within_top_window(
            identity_view,
            species_floor=species_floor,
            genus_floor=genus_floor,
            min_aligned_bp=min_aligned_bp,
            window=window,
        )
        window_hits = [
            hit
            for hit in hits
            if hit[3] and max(item[1] for item in hits) - hit[1] <= window and hit[1] >= species_floor
        ]
        weights = [(hit, abundance[hit[0]] * (hit[1] ** power)) for hit in window_hits]
        total = sum(weight for _, weight in weights)
        mass: dict[str, float] = {}
        if total > 0:
            for hit, weight in weights:
                mass[hit[3]] = mass.get(hit[3], 0.0) + weight / total
        soft.append(mass)
        if not hits or base["ambiguous"] or base["species"] is None:
            calls.append(base)
            continue
        best = max(hits, key=lambda hit: abundance[hit[0]] * (hit[1] ** power))
        top_identity = max(hit[1] for hit in hits)
        if best[3] != base["species"] or top_identity - best[1] > window or best[1] < species_floor:
            calls.append(base)
            continue
        calls.append(
            {
                "species": best[3],
                "genus": genus_of(best[3] or ""),
                "source": best[4],
                "identity": best[1],
                "aligned_bp": best[2],
                "ambiguous": False,
                "ties": (),
            }
        )
    return calls, soft
