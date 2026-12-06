"""Documented decision thresholds. Numbers are computed with these defaults, not by the LLM."""

from __future__ import annotations

from dataclasses import dataclass

# Kim M, Oh H-S, Park S-C, Chun J. Towards a taxonomic coherence between average
# nucleotide identity and 16S rRNA gene sequence similarity for species demarcation
# of prokaryotes. Int J Syst Evol Microbiol. 2014;64:346-351. doi:10.1099/ijs.0.059774-0
SPECIES_16S_IDENTITY = 0.9865

# Operational genus screen used by this package. It is not a formal ICNP rank boundary.
# Yarza et al. (2014) discussed higher-rank 16S thresholds near 94.5% for genera.
GENUS_16S_IDENTITY = 0.945

# Species boundary used for genomes and MAGs (Jain et al. 2018; GTDB practice).
SPECIES_ANI = 0.95
MAG_MIN_ALIGNED_FRACTION = 0.50

# Two species calls within this absolute identity are treated as a tie.
AMBIGUITY_MARGIN = 0.005

# Error-tolerant Nanopore rule: a named species is kept when it sits within this
# absolute identity of the top alignment (1 percentage point).
RELATIVE_IDENTITY_WINDOW = 0.01


@dataclass(frozen=True)
class ChemistryThresholds:
    """Operational identity cutoffs. They are looser than 98.65% when reads are noisy."""

    name: str
    species_identity: float
    genus_identity: float
    min_aligned_bp: int
    use_em: bool
    min_mapq: int | None
    shotgun_identity: float
    shotgun_min_aligned_bp: int


ILLUMINA = ChemistryThresholds(
    name="illumina",
    species_identity=SPECIES_16S_IDENTITY,
    genus_identity=GENUS_16S_IDENTITY,
    min_aligned_bp=200,
    use_em=False,
    min_mapq=None,
    shotgun_identity=0.95,
    shotgun_min_aligned_bp=50,
)

NANOPORE_R10 = ChemistryThresholds(
    name="r10.4.1",
    # R10.4.1 modal accuracy is high enough that 97% keeps most true full-length matches
    # while absorbing residual substitution error. The strict 98.65% flag is still reported.
    species_identity=0.97,
    genus_identity=GENUS_16S_IDENTITY,
    min_aligned_bp=800,
    use_em=True,
    min_mapq=10,
    shotgun_identity=0.94,
    shotgun_min_aligned_bp=200,
)

NANOPORE_R9 = ChemistryThresholds(
    name="r9.4.1",
    # R9.4.1 read identity against a true template commonly lands in the mid-90s.
    species_identity=0.95,
    genus_identity=0.92,
    min_aligned_bp=700,
    use_em=True,
    min_mapq=5,
    shotgun_identity=0.90,
    shotgun_min_aligned_bp=200,
)

# Operational floor for R9.4.1-era full-length reads whose best-hit identity
# against SILVA centres near 0.92 (see the 2021 GridION 16S runs). This is not
# the Kim et al. 98.65% species boundary. Calls also have to fall inside
# RELATIVE_IDENTITY_WINDOW of the top hit.
NANOPORE_R9_TOLERANT = ChemistryThresholds(
    name="r9.4.1-tolerant",
    species_identity=0.90,
    genus_identity=0.85,
    min_aligned_bp=800,
    use_em=True,
    min_mapq=None,
    shotgun_identity=0.90,
    shotgun_min_aligned_bp=200,
)

_BY_NAME = {
    "illumina": ILLUMINA,
    "r10.4.1": NANOPORE_R10,
    "r10": NANOPORE_R10,
    "r9.4.1": NANOPORE_R9,
    "r9": NANOPORE_R9,
    "r9.4.1-tolerant": NANOPORE_R9_TOLERANT,
    "nanopore": NANOPORE_R10,
}


def chemistry_thresholds(name: str) -> ChemistryThresholds:
    key = name.strip().lower().replace(" ", "")
    try:
        return _BY_NAME[key]
    except KeyError as exc:
        known = ", ".join(sorted(set(_BY_NAME)))
        raise ValueError(f"Unknown chemistry {name!r}. Expected one of: {known}") from exc
