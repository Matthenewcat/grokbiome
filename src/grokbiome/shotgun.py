"""Shotgun placement against baseline and culturomics genomes.

External mappers are optional. Tests use the pure-Python aligner on tiny genomes.
Relative abundance is reported both as a read share and normalized by genome length.
The species screen is about 95% identity (ANI for whole genomes; read identity here).
"""

from __future__ import annotations

import shutil
import subprocess
import tempfile
from dataclasses import dataclass
from pathlib import Path

from grokbiome.align import clean_sequence, kmer_containment, kmers_of, sequence_identity
from grokbiome.parsers import SequenceRecord
from grokbiome.thresholds import chemistry_thresholds


@dataclass(frozen=True)
class GenomeRef:
    genome_id: str
    sequence: str
    species: str
    source: str
    length: int
    kmers: frozenset[str]


def load_genome_dir(directory: Path, source: str) -> list[GenomeRef]:
    """One FASTA per genome. The file stem is the id; the first header token after '|' is the species."""
    genomes: list[GenomeRef] = []
    for path in sorted(directory.glob("*.fa")) + sorted(directory.glob("*.fasta")) + sorted(directory.glob("*.fna")):
        text = path.read_text()
        header = ""
        chunks: list[str] = []
        for line in text.splitlines():
            if line.startswith(">"):
                header = line[1:].strip()
            else:
                chunks.append(line.strip())
        sequence = clean_sequence("".join(chunks))
        parts = [part for part in header.split("|") if part]
        species = parts[1] if len(parts) > 1 else (parts[0] if parts else path.stem)
        genomes.append(
            GenomeRef(path.stem, sequence, species, source, len(sequence), frozenset(kmers_of(sequence, k=8)))
        )
    return genomes


def _python_hits(read: str, genomes: list[GenomeRef], identity_floor: float, min_aligned: int) -> list[dict]:
    cleaned = clean_sequence(read)
    ranked = sorted(
        ((kmer_containment(cleaned, genome.kmers), genome) for genome in genomes),
        key=lambda item: item[0],
        reverse=True,
    )
    hits = []
    for _containment, genome in ranked[:4]:
        identity, _matches, aligned = sequence_identity(cleaned, genome.sequence)
        if identity >= identity_floor and aligned >= min_aligned:
            hits.append(
                {
                    "genome_id": genome.genome_id,
                    "species": genome.species,
                    "source": genome.source,
                    "identity": identity,
                    "aligned_bp": aligned,
                    "mapq": None,
                    "length": genome.length,
                }
            )
    hits.sort(key=lambda item: item["identity"], reverse=True)
    return hits


def _minimap_hits(reads: list[SequenceRecord], genomes: list[GenomeRef], preset: str) -> list[list[dict]] | None:
    if shutil.which("minimap2") is None or not genomes:
        return None
    by_id = {genome.genome_id: genome for genome in genomes}
    with tempfile.TemporaryDirectory() as tmp:
        folder = Path(tmp)
        reference = folder / "refs.fasta"
        query = folder / "reads.fasta"
        with reference.open("w") as handle:
            for genome in genomes:
                handle.write(f">{genome.genome_id}\n{genome.sequence}\n")
        with query.open("w") as handle:
            for record in reads:
                handle.write(f">{record.seq_id}\n{clean_sequence(record.sequence)}\n")
        completed = subprocess.run(
            ["minimap2", "-x", preset, "-c", "--secondary=no", str(reference), str(query)],
            check=False,
            capture_output=True,
            text=True,
        )
        if completed.returncode != 0:
            return None
        grouped: dict[str, list[dict]] = {record.seq_id: [] for record in reads}
        for line in completed.stdout.splitlines():
            parts = line.split("\t")
            if len(parts) < 12:
                continue
            query_id, qlen, _qs, _qe, _strand, ref, _rlen, _rs, _re, matches, block, mapq = parts[:12]
            aligned = int(block)
            identity = int(matches) / aligned if aligned else 0.0
            genome = by_id.get(ref)
            if genome is None:
                continue
            grouped.setdefault(query_id, []).append(
                {
                    "genome_id": genome.genome_id,
                    "species": genome.species,
                    "source": genome.source,
                    "identity": identity,
                    "aligned_bp": aligned,
                    "mapq": int(mapq),
                    "length": genome.length,
                    "query_length": int(qlen),
                }
            )
    return [grouped.get(record.seq_id, []) for record in reads]


def _accept(hit: dict, thresholds, platform: str) -> bool:
    if hit["identity"] < thresholds.shotgun_identity:
        return False
    if hit["aligned_bp"] < thresholds.shotgun_min_aligned_bp:
        return False
    if thresholds.min_mapq is not None and hit.get("mapq") is not None and hit["mapq"] < thresholds.min_mapq:
        return False
    if platform == "nanopore" and hit["identity"] < thresholds.shotgun_identity:
        return False
    return True


def _best(hits: list[dict], thresholds, platform: str) -> dict | None:
    accepted = [hit for hit in hits if _accept(hit, thresholds, platform)]
    if not accepted:
        return None
    return max(accepted, key=lambda hit: (hit["identity"], hit["aligned_bp"]))


def resolve_shotgun(
    reads: list[SequenceRecord],
    baseline: list[GenomeRef],
    culturomics: list[GenomeRef],
    *,
    platform: str,
    chemistry: str | None = None,
    mapper: str = "auto",
) -> dict:
    chemistry_name = chemistry or ("illumina" if platform == "illumina" else "r10.4.1")
    thresholds = chemistry_thresholds(chemistry_name)
    preset = "sr" if platform == "illumina" else "map-ont"
    use_minimap = mapper == "minimap2" or (mapper == "auto" and shutil.which("minimap2"))
    minimap_note = None
    before_hits: list[list[dict]]
    after_hits: list[list[dict]]
    if use_minimap:
        mapped_before = _minimap_hits(reads, baseline, preset)
        mapped_after = _minimap_hits(reads, [*baseline, *culturomics], preset)
        if mapped_before is not None and mapped_after is not None:
            before_hits, after_hits = mapped_before, mapped_after
            minimap_note = f"minimap2 -x {preset}"
        else:
            use_minimap = False
    if not use_minimap:
        before_hits = [
            _python_hits(read.sequence, baseline, thresholds.shotgun_identity, thresholds.shotgun_min_aligned_bp)
            for read in reads
        ]
        after_hits = [
            _python_hits(
                read.sequence,
                [*baseline, *culturomics],
                thresholds.shotgun_identity,
                thresholds.shotgun_min_aligned_bp,
            )
            for read in reads
        ]
        minimap_note = "pure-Python semi-global identity (CI fallback; not a substitute for minimap2 on real runs)"
    total_reads = 0.0
    total_bases = 0.0
    resolved_reads = 0.0
    resolved_bases = 0.0
    assigned: dict[str, dict[str, float]] = {}
    per_read = []
    for read, left, right in zip(reads, before_hits, after_hits, strict=True):
        count = float(read.count)
        bases = count * len(clean_sequence(read.sequence))
        total_reads += count
        total_bases += bases
        best_before = _best(left, thresholds, platform)
        best_after = _best(right, thresholds, platform)
        resolved = best_before is None and best_after is not None and best_after["source"] == "culturomics"
        if best_after is not None:
            bucket = assigned.setdefault(
                best_after["species"],
                {
                    "reads": 0.0,
                    "bases": 0.0,
                    "all_reads": 0.0,
                    "genome_length": best_after["length"],
                    "source": best_after["source"],
                },
            )
            bucket["all_reads"] += count
        if resolved:
            resolved_reads += count
            resolved_bases += best_after["aligned_bp"] * count
            bucket = assigned[best_after["species"]]
            bucket["reads"] += count
            bucket["bases"] += best_after["aligned_bp"] * count
        per_read.append(
            {
                "id": read.seq_id,
                "count": count,
                "baseline_species": None if best_before is None else best_before["species"],
                "combined_species": None if best_after is None else best_after["species"],
                "combined_source": None if best_after is None else best_after["source"],
                "identity": None if best_after is None else best_after["identity"],
                "aligned_bp": None if best_after is None else best_after["aligned_bp"],
                "resolved_by_culturomics": resolved,
            }
        )
    length_weights = []
    for species, bucket in assigned.items():
        genome_length = bucket["genome_length"] or 1
        length_weights.append((species, bucket.get("all_reads", 0.0) / genome_length, bucket))
    weight_total = sum(weight for _, weight, _bucket in length_weights) or 1.0
    by_species = []
    for species, weight, bucket in sorted(length_weights, key=lambda item: -item[1]):
        by_species.append(
            {
                "species": species,
                "reads": bucket.get("all_reads", 0.0),
                "resolved_reads": bucket["reads"],
                "resolved_bases": bucket["bases"],
                "genome_length": bucket["genome_length"],
                "length_normalized_relative_abundance": weight / weight_total,
                "read_share_of_all_reads": (bucket.get("all_reads", 0.0) / total_reads) if total_reads else None,
            }
        )
    return {
        "mode": "shotgun",
        "platform": platform,
        "chemistry": thresholds.name,
        "mapper": minimap_note,
        "thresholds": {
            "identity": thresholds.shotgun_identity,
            "min_aligned_bp": thresholds.shotgun_min_aligned_bp,
            "min_mapq": thresholds.min_mapq,
            "species_boundary": "about 95% ANI for genomes; this fallback screens reads at the chemistry identity",
        },
        "n_reads": total_reads,
        "n_bases": total_bases,
        "baseline_genomes": len(baseline),
        "culturomics_genomes": len(culturomics),
        "resolved_by_culturomics": {
            "fraction_of_reads": (resolved_reads / total_reads) if total_reads else None,
            "fraction_of_bases": (resolved_bases / total_bases) if total_bases else None,
            "reads": resolved_reads,
            "bases": resolved_bases,
            "by_species": [row for row in by_species if row["resolved_reads"]],
            "definition": (
                "Reads with no species-level placement on the baseline genomes that receive a "
                "culturomics genome placement once those genomes are added."
            ),
        },
        "abundance": by_species,
        "reads": per_read,
    }


def resolve_assignment_tables(baseline_rows: list[dict], combined_rows: list[dict]) -> dict:
    """Exact resolved fraction from two precomputed read tables.

    Each row needs id, species (or empty), source ('baseline', 'culturomics', or ''), and bases.
    """
    before = {row["id"]: row for row in baseline_rows}
    resolved_reads = 0.0
    resolved_bases = 0.0
    total_reads = 0.0
    total_bases = 0.0
    by_species: dict[str, dict[str, float]] = {}
    for row in combined_rows:
        total_reads += 1
        bases = float(row.get("bases") or 0)
        total_bases += bases
        prior = before.get(row["id"], {})
        prior_species = prior.get("species") or ""
        species = row.get("species") or ""
        source = row.get("source") or ""
        if not prior_species and species and source == "culturomics":
            resolved_reads += 1
            resolved_bases += bases
            bucket = by_species.setdefault(species, {"reads": 0.0, "bases": 0.0})
            bucket["reads"] += 1
            bucket["bases"] += bases
    return {
        "mode": "shotgun-assignments",
        "n_reads": total_reads,
        "resolved_by_culturomics": {
            "fraction_of_reads": (resolved_reads / total_reads) if total_reads else None,
            "fraction_of_bases": (resolved_bases / total_bases) if total_bases else None,
            "reads": resolved_reads,
            "bases": resolved_bases,
            "by_species": [{"species": name, **values} for name, values in sorted(by_species.items())],
        },
    }
