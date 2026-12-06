#!/usr/bin/env python3
"""Map shotgun reads to a documented RefSeq subset and to that subset plus culturomics assemblies."""

from __future__ import annotations

import gzip
import json
import os
import subprocess
import time
from collections import Counter
from pathlib import Path

from grokbiome.culturomics import load_library
from grokbiome.names import genus_of, name_keys

ROOT = Path(__file__).resolve().parents[1]
CACHE = ROOT / "benchmarks" / "cache"
WORK = CACHE / "work"
RESULTS = ROOT / "benchmarks" / "results"
CULT_FNA = WORK / "culturomics_genomes.fna"
BASE_DIR = CACHE / "baseline_genomes"
BASE_FNA = WORK / "baseline_refseq17.fna"
COMBINED = WORK / "shotgun_baseline_plus_culturomics.fna"
META = WORK / "shotgun_ref_meta.json"


def library_by_accession() -> dict[str, str]:
    out = {}
    for record in load_library().records:
        acc = record.get("genome_assembly_accession")
        if acc:
            out[acc] = record["name"]
    return out


def cult_keys() -> set[str]:
    keys: set[str] = set()
    for record in load_library().records:
        for label in (record["name"], record.get("basonym"), record.get("seed_name"), *(record.get("synonyms") or [])):
            if label:
                keys |= name_keys(str(label))
    return keys


def build_refs() -> dict[str, tuple[str, str]]:
    species_of = library_by_accession()
    names = {}
    manifest = json.loads((ROOT / "benchmarks" / "baseline_genome_names.json").read_text())
    for item in manifest:
        names[item["accession"]] = item["name"]
    meta: dict[str, tuple[str, str]] = {}
    if not (BASE_FNA.exists() and COMBINED.exists() and META.exists()):
        with BASE_FNA.open("w") as out:
            for path in sorted(BASE_DIR.glob("*.fna.gz")):
                acc = path.name.replace(".fna.gz", "")
                species = names.get(acc, acc)
                with gzip.open(path, "rt", errors="replace") as handle:
                    for line in handle:
                        if line.startswith(">"):
                            ref_id = f"base::{acc}"
                            meta[ref_id] = (species, "baseline")
                            out.write(f">{ref_id}\n")
                        else:
                            out.write(line)
        with COMBINED.open("w") as out:
            out.write(BASE_FNA.read_text())
            for line in CULT_FNA.read_text().splitlines():
                if line.startswith(">"):
                    token = line[1:].split()[0]
                    acc = token.split("::", 1)[-1]
                    meta[token] = (species_of.get(acc, acc), "culturomics")
                    out.write(line + "\n")
                elif line:
                    out.write(line + "\n")
        META.write_text(json.dumps({k: list(v) for k, v in meta.items()}))
    else:
        meta = {k: (v[0], v[1]) for k, v in json.loads(META.read_text()).items()}
    return meta


def read_ids(path: Path) -> list[str]:
    ids = []
    with path.open() as handle:
        for index, line in enumerate(handle):
            if index % 4 == 0:
                ids.append(line[1:].split()[0])
    return ids


def map_reads(ref: Path, reads: Path, paf: Path, preset: str) -> dict:
    start = time.perf_counter()
    with paf.open("w") as stdout:
        proc = subprocess.Popen(
            ["minimap2", "-x", preset, "-c", "-N", "2", "-t", "4", str(ref), str(reads)],
            stdout=stdout,
            stderr=subprocess.DEVNULL,
        )
        peak = 0
        while proc.poll() is None:
            try:
                for line in Path(f"/proc/{proc.pid}/status").read_text().splitlines():
                    if line.startswith("VmHWM:"):
                        peak = max(peak, int(line.split()[1]))
            except FileNotFoundError:
                pass
            time.sleep(0.4)
    if proc.returncode != 0:
        raise RuntimeError(f"minimap2 failed on {reads.name}")
    return {"seconds": round(time.perf_counter() - start, 1), "max_rss_kb": peak or None}


def assign(paf: Path, meta: dict, min_identity: float, min_aligned: int) -> dict[str, dict]:
    calls = {}
    current = None
    group = []

    def flush(read_id, hits):
        hits = [hit for hit in hits if hit[0] >= min_identity and hit[1] >= min_aligned and hit[2]]
        hits.sort(key=lambda item: item[0], reverse=True)
        if not hits:
            calls[read_id] = {"species": None, "genus": None, "source": None}
            return
        best = hits[0]
        if len(hits) > 1 and hits[0][2] != hits[1][2] and abs(hits[0][0] - hits[1][0]) <= 0.005:
            calls[read_id] = {"species": None, "genus": genus_of(best[2]), "source": None}
            return
        calls[read_id] = {"species": best[2], "genus": genus_of(best[2]), "source": best[3]}

    with paf.open() as handle:
        for line in handle:
            parts = line.split("\t")
            if len(parts) < 12:
                continue
            aligned = int(parts[10])
            if aligned <= 0:
                continue
            identity = int(parts[9]) / aligned
            species, source = meta.get(parts[5], (None, "baseline"))
            hit = (identity, aligned, species, source)
            if parts[0] != current:
                if current is not None:
                    flush(current, group)
                current = parts[0]
                group = [hit]
            else:
                group.append(hit)
        if current is not None:
            flush(current, group)
    return calls


def main() -> None:
    RESULTS.mkdir(parents=True, exist_ok=True)
    sample_path = Path(os.environ.get("SHOTGUN_SAMPLES", ROOT / "benchmarks" / "samples_shotgun.json"))
    samples = json.loads(sample_path.read_text())
    keys = cult_keys()
    meta = build_refs()
    rows = []
    for sample in samples:
        done = RESULTS / f"{sample['run_accession']}.json"
        if done.exists():
            existing = json.loads(done.read_text())
            if existing.get("status") == "ok" and existing.get("mode") == "shotgun":
                rows.append(existing)
                print("skip", sample["run_accession"], flush=True)
                continue
        reads = CACHE / "reads" / sample["fastq"]
        print("shotgun", sample["run_accession"], flush=True)
        if not reads.exists():
            row = {"status": "failed", "run_accession": sample["run_accession"], "error": "fastq missing"}
            rows.append(row)
            continue
        ids = read_ids(reads)
        preset = "sr" if sample["platform"] == "illumina" else "map-ont"
        min_aligned = 50 if sample["platform"] == "illumina" else 200
        try:
            base = map_reads(BASE_FNA, reads, WORK / f"{sample['run_accession']}.base.paf", preset)
            comb = map_reads(COMBINED, reads, WORK / f"{sample['run_accession']}.shot.paf", preset)
            before = assign(WORK / f"{sample['run_accession']}.base.paf", meta, 0.95, min_aligned)
            after = assign(WORK / f"{sample['run_accession']}.shot.paf", meta, 0.95, min_aligned)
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
                "mode": "shotgun",
                "platform": sample["platform"],
                "identity_threshold": 0.95,
                "min_aligned_bp": min_aligned,
                "reads_processed": n,
                "fraction_abundance_culturomics_species": cult_n / n if n else None,
                "fraction_resolved_species": resolved_s / n if n else None,
                "fraction_resolved_genus": resolved_g / n if n else None,
                "fraction_resolved_bases": None,
                "top_culturomics_species_resolved": gain.most_common(8),
                "runtime_seconds": round(base["seconds"] + comb["seconds"], 1),
                "max_rss_kb": max(v for v in (base["max_rss_kb"], comb["max_rss_kb"]) if v),
                "baseline": "17 RefSeq assemblies for the species in benchmarks baseline SOURCES.tsv; not full GTDB",
                "culturomics_assemblies_fasta": str(CULT_FNA),
                "bases_resolved_note": "Base-weighted fraction was not computed; reads were counted equally.",
            }
        except Exception as exc:  # noqa: BLE001
            row = {"status": "failed", "run_accession": sample["run_accession"], "error": str(exc)}
        (RESULTS / f"{sample['run_accession']}.json").write_text(json.dumps(row, indent=2) + "\n")
        rows.append(row)
        print(sample["run_accession"], row.get("status"), row.get("fraction_resolved_species"), flush=True)
    (RESULTS / "summary_shotgun.json").write_text(json.dumps(rows, indent=2) + "\n")


if __name__ == "__main__":
    main()
