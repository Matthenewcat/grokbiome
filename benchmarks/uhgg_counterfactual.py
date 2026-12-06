"""Counterfactual UHGG baseline with culturomics isolates removed.

A species cluster is culturomics-linked when its GTDB binomial is a library
name or skani finds the representative at >=95% ANI and >=50% aligned fraction.
If the representative is a culturomics isolate and a MAG member exists, the
counterfactual representative is the most complete MAG. If no MAG exists, the
cluster is dropped.
"""

from __future__ import annotations

import csv
import gzip
import json
import subprocess
from collections import defaultdict
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
META = Path("/tmp/uhgg/genomes-all_metadata.tsv")
REPS = ROOT / "benchmarks" / "cache" / "uhgg_reps"
WORK = ROOT / "benchmarks" / "cache" / "work" / "sylph"
MAGS = WORK / "replacement_mags"
SYLPH = "/tmp/tools/sylph"
READS = ROOT / "benchmarks" / "cache" / "reads" / "sub"
RESULTS = ROOT / "benchmarks" / "results"
UA = "grokbiome/0.1"


def binomial(label: str) -> str | None:
    text = label.replace("[", "").replace("]", "").replace("_", " ")
    text = text[3:] if text.startswith("s__") else text
    parts = text.split()
    if len(parts) == 2 and parts[1].casefold() not in {"sp", "sp.", "bacterium"}:
        return f"{parts[0]} {parts[1]}".casefold()
    return None


def library_names() -> set[str]:
    keys: set[str] = set()
    path = ROOT / "src" / "grokbiome" / "data" / "culturomics" / "species.jsonl"
    for line in path.read_text(encoding="utf-8").splitlines():
        if not line.strip():
            continue
        record = json.loads(line)
        for label in [record.get("name"), record.get("basonym"), *(record.get("synonyms") or [])]:
            if isinstance(label, str):
                name = binomial(label)
                if name:
                    keys.add(name)
    return keys


def clusters(keys: set[str]) -> dict[str, dict]:
    skani: dict[str, str] = {}
    best = WORK / "cult_vs_uhgg_best.tsv"
    if best.exists():
        for row in csv.DictReader(best.open(), delimiter="\t"):
            if str(row.get("has_baseline_95")).lower() == "true":
                skani[row["best_uhgg"].replace(".fna", "")] = row["species"]
    grouped: dict[str, dict] = defaultdict(lambda: {"mags": [], "isolates": 0, "name": "", "type": ""})
    with META.open() as handle:
        for row in csv.DictReader(handle, delimiter="\t"):
            item = grouped[row["Species_rep"]]
            item["name"] = row["Lineage"].split(";")[-1].replace("s__", "")
            if row["Genome"] == row["Species_rep"]:
                item["type"] = row["Genome_type"]
                item["ftp"] = row["FTP_download"]
            if row["Genome_type"] == "MAG":
                item["mags"].append((float(row["Completeness"] or 0), int(row["Length"] or 0), row["Genome"], row["FTP_download"]))
            else:
                item["isolates"] += 1
    linked = {}
    for rep, item in grouped.items():
        name = binomial(item["name"])
        by_name = name in keys if name else False
        by_ani = rep in skani
        if not by_name and not by_ani:
            continue
        if item["type"] == "MAG":
            action = "keep_mag"
            replacement = None
        elif item["mags"]:
            action = "replace"
            replacement = max(item["mags"])
        else:
            action = "drop"
            replacement = None
        linked[rep] = {
            "name": item["name"],
            "action": action,
            "link": "name" if by_name else "ani95",
            "replacement": replacement[2] if replacement else "",
            "replacement_ftp": replacement[3] if replacement else "",
            "library_species": skani.get(rep, item["name"] if by_name else ""),
        }
    return linked


def extract_fasta(gff_gz: Path, dest: Path) -> None:
    if dest.exists() and dest.stat().st_size > 1000:
        return
    text = gzip.open(gff_gz, "rt", errors="replace").read()
    marker = text.find(">")
    if marker < 0:
        raise RuntimeError(f"no fasta in {gff_gz}")
    dest.write_text(text[marker:])


def download(url: str, dest: Path) -> None:
    if dest.exists() and dest.stat().st_size > 1000:
        return
    dest.parent.mkdir(parents=True, exist_ok=True)
    https = url.replace("ftp://", "https://")
    subprocess.run(
        ["curl", "-fsSL", "--retry", "5", "--retry-all-errors", "-A", UA, "-o", str(dest), https],
        check=True,
    )


def abundance(row: dict) -> float:
    return float(row.get("Sequence_abundance") or 0) / 100.0


def profile(db: Path, sample: dict, dest: Path) -> None:
    if dest.exists() and dest.stat().st_size > 0:
        return
    run = sample["run_accession"]
    cmd = [SYLPH, "profile", "-t", "3", "-u", "-o", str(dest), str(db)]
    fastq = READS / f"{run}.fastq"
    if sample["platform"] == "illumina":
        r1 = WORK / "pairs" / f"{run}_R1.fastq"
        r2 = WORK / "pairs" / f"{run}_R2.fastq"
        cmd.extend(["-1", str(r1), "-2", str(r2)])
    else:
        cmd.extend(["-r", str(fastq)])
    subprocess.run(cmd, check=True)


def main() -> None:
    keys = library_names()
    linked = clusters(keys)
    counts = defaultdict(int)
    for item in linked.values():
        counts[item["action"]] += 1
    print(dict(counts), "linked", len(linked), flush=True)
    MAGS.mkdir(parents=True, exist_ok=True)
    for rep, item in linked.items():
        if item["action"] != "replace":
            continue
        gff = MAGS / f"{item['replacement']}.gff.gz"
        fasta = MAGS / f"{item['replacement']}.fna"
        download(item["replacement_ftp"], gff)
        extract_fasta(gff, fasta)
        print("replacement", item["name"], item["replacement"], flush=True)
    genomes = []
    for path in sorted(REPS.glob("*.fna")):
        rep = path.stem
        action = linked.get(rep, {}).get("action")
        if action in {"drop", "replace"}:
            continue
        genomes.append(path)
    genomes.extend(sorted(MAGS.glob("*.fna")))
    listing = WORK / "uhgg_counterfactual.txt"
    listing.write_text("\n".join(str(path) for path in genomes) + "\n")
    db = WORK / "uhgg_counterfactual.syldb"
    if not db.exists():
        subprocess.run([SYLPH, "sketch", "-t", "4", "--gl", str(listing), "-o", str(WORK / "uhgg_counterfactual")], check=True)
    samples = json.loads((ROOT / "benchmarks" / "samples_shotgun.json").read_text())
    lines = ["run\tplatform\tresolved_by_culturomics_pct\tnamed_by_culturomics_pct\tdropped_genomes_detected\tmags_kept_or_replaced_detected"]
    for sample in samples:
        run = sample["run_accession"]
        dest = WORK / f"{run}.nocult.tsv"
        profile(db, sample, dest)
        full_path = WORK / f"{run}.uhgg.tsv"
        full = list(csv.DictReader(full_path.open(), delimiter="\t")) if full_path.exists() else []
        resolved = named = 0.0
        drop_n = mag_n = 0
        for row in full:
            genome = Path(row["Genome_file"]).stem
            item = linked.get(genome)
            if not item:
                continue
            share = abundance(row)
            if item["action"] == "drop":
                resolved += share
                drop_n += 1
            else:
                named += share
                mag_n += 1
        lines.append(
            "\t".join(
                [
                    run,
                    sample["platform"],
                    f"{100 * resolved:.4f}",
                    f"{100 * named:.4f}",
                    str(drop_n),
                    str(mag_n),
                ]
            )
        )
        print(lines[-1], flush=True)
    (RESULTS / "shotgun_leave_culturomics_out.tsv").write_text("\n".join(lines) + "\n")
    with (RESULTS / "uhgg_culturomics_clusters.tsv").open("w", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=["representative", "name", "action", "link", "replacement", "library_species"], delimiter="\t")
        writer.writeheader()
        for rep, item in sorted(linked.items()):
            payload = {"representative": rep, **item}
            payload.pop("replacement_ftp", None)
            writer.writerow(payload)


if __name__ == "__main__":
    main()
