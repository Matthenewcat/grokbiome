"""MAG species placement by ANI and aligned fraction.

skani and fastANI are used when they are on PATH. Otherwise a Mash-style k-mer
estimate is the CI fallback. It is not a substitute for skani on real bins.
Species: ANI >= 95% and aligned fraction >= 50%, both configurable.
"""

from __future__ import annotations

import math
import shutil
import subprocess
import tempfile
from dataclasses import dataclass
from pathlib import Path

from grokbiome.align import clean_sequence


@dataclass(frozen=True)
class MagRecord:
    mag_id: str
    sequence: str
    completeness: float | None = None
    contamination: float | None = None
    abundance: float | None = None


@dataclass(frozen=True)
class GenomeSketch:
    genome_id: str
    species: str
    source: str
    accession: str | None
    sequence: str


def mimag_quality(completeness: float | None, contamination: float | None) -> str:
    if completeness is None or contamination is None:
        return "unknown"
    if completeness >= 90 and contamination < 5:
        return "high"
    if completeness >= 50 and contamination < 10:
        return "medium"
    return "low"


def _kmers(sequence: str, k: int, cap: int) -> set[str]:
    sequence = clean_sequence(sequence)
    total = len(sequence) - k + 1
    if total <= 0:
        return set()
    step = max(1, total // cap)
    return {sequence[index : index + k] for index in range(0, total, step)}


def mash_ani(query: str, reference: str, k: int = 15, cap: int = 20000) -> tuple[float, float]:
    """Return estimated ANI and query containment (aligned-fraction proxy)."""
    left, right = _kmers(query, k, cap), _kmers(reference, k, cap)
    if not left or not right:
        return 0.0, 0.0
    shared = len(left & right)
    union = len(left) + len(right) - shared
    jaccard = shared / union if union else 0.0
    if jaccard <= 0:
        ani = 0.0
    else:
        distance = -(1 / k) * math.log((2 * jaccard) / (1 + jaccard))
        ani = max(0.0, 1 - distance)
    return ani, shared / len(left)


def _external_ani(query: str, reference: str) -> tuple[float, float, str] | None:
    if shutil.which("skani") is None and shutil.which("fastANI") is None:
        return None
    with tempfile.TemporaryDirectory() as tmp:
        folder = Path(tmp)
        query_path = folder / "query.fa"
        ref_path = folder / "ref.fa"
        query_path.write_text(f">query\n{clean_sequence(query)}\n")
        ref_path.write_text(f">ref\n{clean_sequence(reference)}\n")
        if shutil.which("skani"):
            completed = subprocess.run(
                ["skani", "dist", "-q", str(query_path), "-r", str(ref_path), "-o", str(folder / "out.tsv")],
                check=False,
                capture_output=True,
                text=True,
            )
            if completed.returncode == 0 and (folder / "out.tsv").exists():
                lines = (folder / "out.tsv").read_text().splitlines()
                if len(lines) >= 2:
                    parts = lines[1].split("\t")
                    # skani columns include Ref, Query, ANI, Align_fraction_ref, Align_fraction_query
                    ani = float(parts[2]) / 100 if float(parts[2]) > 1 else float(parts[2])
                    af = float(parts[4]) / 100 if float(parts[4]) > 1 else float(parts[4])
                    return ani, af, "skani"
        if shutil.which("fastANI"):
            completed = subprocess.run(
                ["fastANI", "-q", str(query_path), "-r", str(ref_path), "-o", str(folder / "ani.txt")],
                check=False,
                capture_output=True,
                text=True,
            )
            if completed.returncode == 0 and (folder / "ani.txt").exists():
                parts = (folder / "ani.txt").read_text().split()
                if len(parts) >= 3:
                    return float(parts[2]) / 100, 1.0, "fastANI"
    return None


def compare(query: str, reference: str) -> tuple[float, float, str]:
    external = _external_ani(query, reference)
    if external is not None:
        return external
    ani, aligned = mash_ani(query, reference)
    return ani, aligned, "mash-kmer"


def _best(mag: MagRecord, genomes: list[GenomeSketch], min_ani: float, min_af: float) -> dict | None:
    """Prefer a hit that passes both thresholds. A higher ANI that fails aligned fraction does not hide one that passes."""
    best = None
    for genome in genomes:
        ani, aligned, method = compare(mag.sequence, genome.sequence)
        passes = ani >= min_ani and aligned >= min_af
        candidate = {
            "genome_id": genome.genome_id,
            "species": genome.species,
            "source": genome.source,
            "accession": genome.accession,
            "ani": ani,
            "aligned_fraction": aligned,
            "method": method,
            "passes": passes,
        }
        if best is None:
            best = candidate
            continue
        if passes and not best["passes"]:
            best = candidate
        elif passes == best["passes"] and ani > best["ani"]:
            best = candidate
    if best is None or not best["passes"]:
        return None
    return best


def load_mag_dir(directory: Path) -> list[MagRecord]:
    mags = []
    paths = sorted(directory.glob("*.fa")) + sorted(directory.glob("*.fasta")) + sorted(directory.glob("*.fna"))
    for path in paths:
        sequence = "".join(line.strip() for line in path.read_text().splitlines() if not line.startswith(">"))
        mags.append(MagRecord(path.stem, sequence))
    return mags


def apply_quality_table(mags: list[MagRecord], rows: list[dict]) -> list[MagRecord]:
    by_id = {row["mag_id"]: row for row in rows}
    updated = []
    for mag in mags:
        row = by_id.get(mag.mag_id, {})
        completeness = row.get("completeness", mag.completeness)
        contamination = row.get("contamination", mag.contamination)
        abundance = row.get("abundance", mag.abundance)
        updated.append(
            MagRecord(
                mag.mag_id,
                mag.sequence,
                None if completeness in (None, "") else float(completeness),
                None if contamination in (None, "") else float(contamination),
                None if abundance in (None, "") else float(abundance),
            )
        )
    return updated


def resolve_mags(
    mags: list[MagRecord],
    baseline: list[GenomeSketch],
    culturomics: list[GenomeSketch],
    *,
    min_ani: float = 0.95,
    min_aligned_fraction: float = 0.50,
) -> dict:
    rows = []
    for mag in mags:
        before = _best(mag, baseline, min_ani, min_aligned_fraction)
        after = _best(mag, [*baseline, *culturomics], min_ani, min_aligned_fraction)
        if before is not None:
            status = "already_known"
        elif after is not None and after["source"] == "culturomics":
            status = "resolved_by_culturomics"
        else:
            status = "still_unknown"
        hit = after or before
        quality = mimag_quality(mag.completeness, mag.contamination)
        rows.append(
            {
                "mag_id": mag.mag_id,
                "quality": quality,
                "completeness": mag.completeness,
                "contamination": mag.contamination,
                "abundance": mag.abundance,
                "status": status,
                "best_hit": None if hit is None else hit["species"],
                "ani": None if hit is None else hit["ani"],
                "aligned_fraction": None if hit is None else hit["aligned_fraction"],
                "method": None if hit is None else hit["method"],
                "source": None if hit is None else hit["source"],
                "accession": None if hit is None else hit["accession"],
                "genome_id": None if hit is None else hit["genome_id"],
            }
        )

    def _rate(subset: list[dict], weighted: bool) -> float | None:
        if not subset:
            return None
        if weighted:
            total = sum(row["abundance"] or 0 for row in subset)
            if total <= 0:
                return None
            gained = sum(row["abundance"] or 0 for row in subset if row["status"] == "resolved_by_culturomics")
            return gained / total
        gained = sum(1 for row in subset if row["status"] == "resolved_by_culturomics")
        return gained / len(subset)

    by_quality = {}
    for label in ("high", "medium", "low", "unknown"):
        subset = [row for row in rows if row["quality"] == label]
        by_quality[label] = {
            "n_mags": len(subset),
            "fraction_resolved": _rate(subset, weighted=False),
            "fraction_resolved_abundance_weighted": _rate(subset, weighted=True),
        }
    return {
        "mode": "mags",
        "thresholds": {"min_ani": min_ani, "min_aligned_fraction": min_aligned_fraction},
        "method_note": (
            "Species assignment requires ANI >= the threshold and aligned fraction >= the threshold "
            "(GTDB/MIMAG-style species boundary). The pure-Python path estimates both from k-mer Jaccard "
            "and query containment."
        ),
        "n_mags": len(rows),
        "fraction_resolved": _rate(rows, weighted=False),
        "fraction_resolved_abundance_weighted": _rate(rows, weighted=True),
        "by_mimag_quality": by_quality,
        "mags": rows,
    }
