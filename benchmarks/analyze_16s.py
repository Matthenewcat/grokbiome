#!/usr/bin/env python3
"""Map subsampled 16S reads to SILVA 138.2 and to SILVA plus culturomics 16S genes."""

from __future__ import annotations

import json
import subprocess
import time
from collections import Counter
from pathlib import Path

from grokbiome.classify16s import region_name
from grokbiome.culturomics import load_library
from grokbiome.names import binomial, genus_of, name_keys
from grokbiome.thresholds import ChemistryThresholds, chemistry_thresholds

ROOT = Path(__file__).resolve().parents[1]
CACHE = ROOT / "benchmarks" / "cache"
WORK = CACHE / "work"
RESULTS = ROOT / "benchmarks" / "results"
SILVA = WORK / "silva_138.2_nr99.fasta"
CULT = ROOT / "src" / "grokbiome" / "data" / "culturomics" / "type_16s.fasta"
COMBINED = WORK / "silva_plus_culturomics_16s.fasta"
META = WORK / "ref16s_meta.json"


def cult_keys() -> set[str]:
    keys: set[str] = set()
    for record in load_library().records:
        for label in (record["name"], record.get("basonym"), record.get("seed_name"), *(record.get("synonyms") or [])):
            if label:
                keys |= name_keys(str(label))
    return keys


def silva_species(header: str) -> str | None:
    parts = header.split(None, 1)
    if len(parts) < 2:
        return None
    tip = parts[1].split(";")[-1].strip()
    name = binomial(tip)
    words = name.split()
    if len(words) >= 2 and words[1].lower() not in {"sp.", "sp", "bacterium"}:
        return f"{words[0]} {words[1]}"
    return None


def build_refs() -> dict[str, tuple[str | None, str]]:
    if not SILVA.exists():
        raise SystemExit(f"missing {SILVA}")
    meta: dict[str, tuple[str | None, str]] = {}
    if not META.exists() or not COMBINED.exists():
        print("indexing SILVA headers", flush=True)
        with SILVA.open() as handle, COMBINED.open("w") as combined:
            for line in handle:
                if line.startswith(">"):
                    token = line[1:].split()[0]
                    meta[token] = (silva_species(line[1:].strip()), "baseline")
                combined.write(line)
            for line in CULT.read_text().splitlines():
                if line.startswith(">"):
                    parts = line[1:].split("|")
                    ref_id = "cult::" + parts[0]
                    species = parts[1] if len(parts) > 1 else None
                    meta[ref_id] = (species, "culturomics")
                    combined.write(f">{ref_id}\n")
                elif line:
                    combined.write(line + "\n")
        META.write_text(json.dumps({k: list(v) for k, v in meta.items()}))
        print("references", len(meta), flush=True)
    else:
        raw = json.loads(META.read_text())
        meta = {key: (value[0], value[1]) for key, value in raw.items()}
    return meta


def read_ids_and_median(path: Path) -> tuple[list[str], int]:
    ids: list[str] = []
    lengths: list[int] = []
    with path.open() as handle:
        for index, line in enumerate(handle):
            if index % 4 == 0:
                ids.append(line[1:].split()[0])
            elif index % 4 == 1:
                lengths.append(len(line.strip()))
    median = sorted(lengths)[len(lengths) // 2] if lengths else 0
    return ids, median


def map_reads(ref: Path, reads: Path, paf: Path, preset: str) -> dict:
    """GNU time is not installed here, so peak RSS is read from /proc."""
    paf.parent.mkdir(parents=True, exist_ok=True)
    start = time.perf_counter()
    with paf.open("w") as stdout:
        proc = subprocess.Popen(
            ["minimap2", "-x", preset, "-c", "-N", "3", "-t", "4", str(ref), str(reads)],
            stdout=stdout,
            stderr=subprocess.PIPE,
            text=True,
        )
        peak = 0
        while proc.poll() is None:
            status = Path(f"/proc/{proc.pid}/status")
            try:
                for line in status.read_text().splitlines():
                    if line.startswith("VmHWM:"):
                        peak = max(peak, int(line.split()[1]))
            except FileNotFoundError:
                pass
            time.sleep(0.3)
        stderr = proc.stderr.read() if proc.stderr else ""
    elapsed = time.perf_counter() - start
    if proc.returncode != 0:
        raise RuntimeError(stderr[-1000:])
    return {"seconds": round(elapsed, 1), "max_rss_kb": peak or None}


def assign(paf: Path, meta: dict, thresholds) -> dict[str, dict]:
    calls: dict[str, dict] = {}
    current = None
    group: list[tuple[float, int, str | None, str, int]] = []

    def flush(read_id: str, hits: list) -> None:
        eligible = [hit for hit in hits if hit[0] >= thresholds.genus_identity and hit[1] >= thresholds.min_aligned_bp]
        if thresholds.min_mapq is not None:
            eligible = [hit for hit in eligible if hit[4] >= thresholds.min_mapq]
        eligible.sort(key=lambda item: item[0], reverse=True)
        species_hits = [hit for hit in eligible if hit[0] >= thresholds.species_identity and hit[2]]
        if not species_hits:
            genus = genus_of(eligible[0][2]) if eligible and eligible[0][2] else None
            calls[read_id] = {"species": None, "genus": genus, "source": None}
            return
        best = species_hits[0]
        if (
            len(species_hits) > 1
            and species_hits[0][2] != species_hits[1][2]
            and abs(species_hits[0][0] - species_hits[1][0]) <= 0.005
        ):
            calls[read_id] = {"species": None, "genus": genus_of(best[2] or ""), "source": None, "ambiguous": True}
            return
        calls[read_id] = {
            "species": best[2],
            "genus": genus_of(best[2] or ""),
            "source": best[3],
            "ambiguous": False,
        }

    with paf.open() as handle:
        for line in handle:
            parts = line.split("\t")
            if len(parts) < 12:
                continue
            read_id = parts[0]
            aligned = int(parts[10])
            if aligned <= 0:
                continue
            identity = int(parts[9]) / aligned
            species, source = meta.get(parts[5], (None, "baseline"))
            hit = (identity, aligned, species, source, int(parts[11]))
            if read_id != current:
                if current is not None:
                    flush(current, group)
                current = read_id
                group = [hit]
            else:
                group.append(hit)
        if current is not None:
            flush(current, group)
    return calls


def main() -> None:
    RESULTS.mkdir(parents=True, exist_ok=True)
    samples = json.loads((ROOT / "benchmarks" / "samples_16s.json").read_text())
    keys = cult_keys()
    meta = build_refs()
    rows = []
    for sample in samples:
        reads = CACHE / "reads" / sample["fastq"]
        print("mapping", sample["run_accession"], flush=True)
        if not reads.exists():
            row = {"run_accession": sample["run_accession"], "status": "failed", "error": "fastq missing"}
            rows.append(row)
            continue
        ids, median = read_ids_and_median(reads)
        preset = "sr" if sample["platform"] == "illumina" else "map-ont"
        if sample["platform"] == "nanopore":
            # Flow-cell chemistry was not stated in the sources checked. Use the
            # 98.65% species boundary and the package full-length minimum of 800 bp.
            thresholds = ChemistryThresholds("strict-9865", 0.9865, 0.945, 800, False, None, 0.95, 200)
        else:
            thresholds = chemistry_thresholds("illumina")
        try:
            base = map_reads(SILVA, reads, WORK / f"{sample['run_accession']}.silva.paf", preset)
            comb = map_reads(COMBINED, reads, WORK / f"{sample['run_accession']}.combined.paf", preset)
            before = assign(WORK / f"{sample['run_accession']}.silva.paf", meta, thresholds)
            after = assign(WORK / f"{sample['run_accession']}.combined.paf", meta, thresholds)
            gain = Counter()
            cult_n = resolved_s = resolved_g = 0
            for read_id in ids:
                left = before.get(read_id, {})
                right = after.get(read_id, {})
                species = right.get("species")
                if species and name_keys(species) & keys:
                    cult_n += 1
                if not left.get("species") and species and right.get("source") == "culturomics":
                    resolved_s += 1
                    gain[species] += 1
                if not left.get("genus") and right.get("genus") and right.get("source") == "culturomics":
                    resolved_g += 1
            n = len(ids)
            row = {
                "status": "ok",
                "run_accession": sample["run_accession"],
                "mode": "16s",
                "platform": sample["platform"],
                "chemistry_threshold": thresholds.name,
                "species_identity_threshold": thresholds.species_identity,
                "genus_identity_threshold": thresholds.genus_identity,
                "min_aligned_bp": thresholds.min_aligned_bp,
                "reads_processed": n,
                "median_read_length": median,
                "region_label_from_median_length": region_name(median),
                "fraction_abundance_culturomics_species": cult_n / n if n else None,
                "fraction_resolved_species": resolved_s / n if n else None,
                "fraction_resolved_genus": resolved_g / n if n else None,
                "top_culturomics_species_resolved": gain.most_common(8),
                "runtime_seconds": round(base["seconds"] + comb["seconds"], 1),
                "max_rss_kb": max(v for v in (base["max_rss_kb"], comb["max_rss_kb"]) if v is not None),
                "baseline": "SILVA 138.2 SSURef NR99 plus bundled culturomics type-strain 16S",
            }
        except Exception as exc:  # noqa: BLE001
            row = {"status": "failed", "run_accession": sample["run_accession"], "error": str(exc)}
        (RESULTS / f"{sample['run_accession']}.json").write_text(json.dumps(row, indent=2) + "\n")
        rows.append(row)
        print(row.get("run_accession"), row.get("status"), row.get("fraction_resolved_species"), flush=True)
    (RESULTS / "summary_16s.json").write_text(json.dumps(rows, indent=2) + "\n")


if __name__ == "__main__":
    main()
