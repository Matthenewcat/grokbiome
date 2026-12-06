"""Profile the ten shotgun samples with sylph against UHGG v2 representatives.

The baseline database is the 4,744 UHGG v2.0.2 species-representative genomes.
The culturomics database is the 380 bundled assemblies. A culturomics genome is
"resolved" when sylph detects it and skani finds no UHGG representative at
ANI >= 95% with aligned fraction >= 0.5. Abundance is sylph sequence abundance
with --estimate-unknown, so the share includes the unclassified fraction.
minimap2 against the 17-genome RefSeq subset remains the "before" figure.
"""

from __future__ import annotations

import csv
import json
import subprocess
import time
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
WORK = ROOT / "benchmarks" / "cache" / "work" / "sylph"
UHGG = ROOT / "benchmarks" / "cache" / "uhgg_reps"
CULT = ROOT / "benchmarks" / "cache" / "culturomics_genomes"
READS = ROOT / "benchmarks" / "cache" / "reads" / "sub"
RESULTS = ROOT / "benchmarks" / "results"
SYLPH = "/tmp/tools/sylph"
SKANI = "/tmp/tools/skani"
META = Path("/tmp/uhgg/genomes-all_metadata.tsv")


def execute(cmd: list[str], log: Path | None = None) -> None:
    print(" ".join(cmd[:12]), "...", flush=True)
    if log is None:
        subprocess.run(cmd, check=True)
        return
    with log.open("w") as handle:
        subprocess.run(cmd, check=True, stdout=handle, stderr=subprocess.STDOUT)


def split_illumina(src: Path, r1: Path, r2: Path) -> None:
    r1.parent.mkdir(parents=True, exist_ok=True)
    if r1.exists() and r2.exists() and r1.stat().st_size > 0 and r2.stat().st_size > 0:
        return
    with src.open() as source, r1.open("w") as left, r2.open("w") as right:
        while True:
            header = source.readline()
            if not header:
                break
            seq = source.readline()
            plus = source.readline()
            qual = source.readline()
            target = left if header.rstrip().endswith("/1") else right
            target.write(header)
            target.write(seq)
            target.write(plus)
            target.write(qual)


def cult_names() -> dict[str, str]:
    names: dict[str, str] = {}
    path = ROOT / "src" / "grokbiome" / "data" / "culturomics" / "species.jsonl"
    for line in path.read_text(encoding="utf-8").splitlines():
        if not line.strip():
            continue
        record = json.loads(line)
        accession = record.get("genome_assembly_accession")
        if accession:
            names[accession] = record["name"]
    return names


def sketch() -> tuple[Path, Path]:
    WORK.mkdir(parents=True, exist_ok=True)
    genomes = sorted(UHGG.glob("*.fna"))
    if len(genomes) < 4700:
        raise SystemExit(f"UHGG representative FASTA count is {len(genomes)}, expected about 4744")
    uhgg_list = WORK / "uhgg_genomes.txt"
    uhgg_list.write_text("\n".join(str(path) for path in genomes) + "\n")
    uhgg_db = WORK / "uhgg_reps.syldb"
    if not uhgg_db.exists():
        execute([SYLPH, "sketch", "-t", "4", "--gl", str(uhgg_list), "-o", str(WORK / "uhgg_reps")])
    cult_files = sorted(CULT.glob("*.fna.gz"))
    cult_list = WORK / "cult_genomes.txt"
    cult_list.write_text("\n".join(str(path) for path in cult_files) + "\n")
    cult_db = WORK / "cult.syldb"
    if not cult_db.exists():
        execute([SYLPH, "sketch", "-t", "4", "--gl", str(cult_list), "-o", str(WORK / "cult")])
    return uhgg_db, cult_db


def novel_culturomics(names: dict[str, str]) -> dict[str, dict]:
    """Best UHGG neighbor for each culturomics genome. ANI and AF are percent."""
    marker = WORK / "cult_vs_uhgg_best.tsv"
    if marker.exists() and marker.stat().st_size > 0:
        return _read_best(marker)
    dist = WORK / "cult_vs_uhgg.tsv"
    execute(
        [
            SKANI,
            "dist",
            "-t",
            "4",
            "--ql",
            str(WORK / "cult_genomes.txt"),
            "--rl",
            str(WORK / "uhgg_genomes.txt"),
            "--min-af",
            "30",
            "-o",
            str(dist),
        ]
    )
    return _reduce_dist(dist, names, marker)


def _reduce_dist(dist: Path, names: dict[str, str], marker: Path) -> dict[str, dict]:
    best: dict[str, dict] = {}
    with dist.open() as handle:
        handle.readline()
        for line in handle:
            parts = line.rstrip("\n").split("\t")
            if len(parts) < 5:
                continue
            ref, query, ani_s, af_ref_s, af_query_s = parts[:5]
            ani = float(ani_s)
            af_ref = float(af_ref_s)
            af_query = float(af_query_s)
            cult = _cult_accession(ref) or _cult_accession(query)
            other = query if _cult_accession(ref) else ref
            if cult is None:
                continue
            row = best.get(cult)
            if row is None or ani > row["best_ani"]:
                best[cult] = {
                    "best_ani": ani,
                    "best_af": max(af_ref, af_query),
                    "best_uhgg": Path(other).stem,
                }
    rows = []
    result = {}
    for accession, species in names.items():
        hit = best.get(accession, {"best_ani": None, "best_af": None, "best_uhgg": ""})
        ani = hit["best_ani"]
        af = hit["best_af"]
        has_baseline = ani is not None and ani >= 95 and (af or 0) >= 50
        # skani reports ANI as percent and AF as percent.
        record = {
            "accession": accession,
            "species": species,
            "best_ani": ani,
            "best_af": af,
            "best_uhgg": hit["best_uhgg"],
            "has_baseline_95": has_baseline,
        }
        result[accession] = record
        rows.append(record)
    with marker.open("w", newline="") as handle:
        writer = csv.DictWriter(
            handle,
            fieldnames=["accession", "species", "best_ani", "best_af", "best_uhgg", "has_baseline_95"],
            delimiter="\t",
        )
        writer.writeheader()
        writer.writerows(rows)
    return result


def _read_best(marker: Path) -> dict[str, dict]:
    with marker.open() as handle:
        return {row["accession"]: row for row in csv.DictReader(handle, delimiter="\t")}


def _cult_accession(path: str) -> str | None:
    name = Path(path).name
    if name.startswith("GC"):
        return name.split(".fna")[0]
    return None


def parse_profile(path: Path) -> list[dict]:
    with path.open() as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


def abundance_of(row: dict) -> float:
    """Sylph writes sequence abundance as a percent of the sample, including values below 1."""
    raw = row.get("Sequence_abundance") or row.get("Taxonomic_abundance") or "0"
    return float(raw) / 100.0


def profile_sample(run: str, platform: str, dbs: list[Path], dest: Path) -> dict:
    if dest.exists() and dest.stat().st_size > 0:
        rows = parse_profile(dest)
        return {"rows": rows, "seconds": None, "max_rss_kb": None}
    cmd = [SYLPH, "profile", "-t", "3", "-u", "-o", str(dest), *[str(db) for db in dbs]]
    if platform == "illumina":
        r1 = WORK / "pairs" / f"{run}_R1.fastq"
        r2 = WORK / "pairs" / f"{run}_R2.fastq"
        split_illumina(READS / f"{run}.fastq", r1, r2)
        cmd.extend(["-1", str(r1), "-2", str(r2)])
    else:
        cmd.extend(["-r", str(READS / f"{run}.fastq")])
    start = time.perf_counter()
    proc = subprocess.Popen(cmd, stderr=subprocess.PIPE, text=True)
    peak = 0
    while proc.poll() is None:
        status = Path(f"/proc/{proc.pid}/status")
        try:
            for line in status.read_text().splitlines():
                if line.startswith("VmHWM:"):
                    peak = max(peak, int(line.split()[1]))
        except FileNotFoundError:
            pass
        time.sleep(0.4)
    stderr = proc.stderr.read() if proc.stderr else ""
    if proc.returncode != 0:
        raise RuntimeError(stderr[-1500:])
    return {
        "rows": parse_profile(dest),
        "seconds": round(time.perf_counter() - start, 1),
        "max_rss_kb": peak or None,
    }


def main() -> None:
    names = cult_names()
    uhgg_db, cult_db = sketch()
    novelty = novel_culturomics(names)
    novel = {acc for acc, row in novelty.items() if str(row.get("has_baseline_95")).lower() not in {"true", "1"}}
    # _read_best returns strings. Normalise.
    novel = set()
    known = set()
    for acc, row in novelty.items():
        flag = row.get("has_baseline_95")
        if flag is True or str(flag).lower() == "true":
            known.add(acc)
        else:
            novel.add(acc)
    samples = json.loads((ROOT / "benchmarks" / "samples_shotgun.json").read_text())
    summary = []
    for sample in samples:
        run = sample["run_accession"]
        platform = sample["platform"]
        before = json.loads((RESULTS / f"{run}.json").read_text())
        try:
            base = profile_sample(run, platform, [uhgg_db], WORK / f"{run}.uhgg.tsv")
            comb = profile_sample(run, platform, [uhgg_db, cult_db], WORK / f"{run}.combined.tsv")
        except RuntimeError as exc:
            summary.append({"run_accession": run, "status": "failed", "error": str(exc)})
            print("FAILED", run, exc, flush=True)
            continue
        resolved_share = 0.0
        resolved_species: dict[str, float] = {}
        cult_share = 0.0
        for row in comb["rows"]:
            accession = _cult_accession(row.get("Genome_file", ""))
            if not accession:
                continue
            share = abundance_of(row)
            cult_share += share
            if accession in novel:
                resolved_share += share
                species = names.get(accession, accession)
                resolved_species[species] = resolved_species.get(species, 0.0) + share
        top = sorted(resolved_species.items(), key=lambda item: item[1], reverse=True)[:8]
        out = {
            "status": "ok",
            "run_accession": run,
            "platform": platform,
            "before_minimap2_17refseq": {
                "fraction_abundance_culturomics_species": before.get("fraction_abundance_culturomics_species"),
                "fraction_resolved_species": before.get("fraction_resolved_species"),
                "reads_processed": before.get("reads_processed"),
            },
            "after_sylph_uhgg_v2": {
                "uhgg_genomes_detected": sum(1 for row in base["rows"] if row.get("Genome_file")),
                "culturomics_sequence_abundance": cult_share,
                "resolved_sequence_abundance": resolved_share,
                "resolved_species": top,
                "novel_cult_genomes_in_library": len(novel),
                "cult_genomes_with_uhgg_95": len(known),
            },
            "runtime_seconds": comb.get("seconds"),
            "max_rss_kb": comb.get("max_rss_kb"),
            "baseline": "UHGG v2.0.2 species representatives (4744) plus 380 culturomics assemblies",
            "abundance": "sylph profile --estimate-unknown sequence abundance",
            "resolved_definition": "sylph detection of a culturomics genome whose best UHGG representative is below 95% ANI or 50% aligned fraction",
        }
        (RESULTS / f"{run}_sylph.json").write_text(json.dumps(out, indent=2) + "\n")
        summary.append(out)
        print(
            run,
            "before_resolved",
            round(100 * (before.get("fraction_resolved_species") or 0), 3),
            "after_resolved_share",
            round(100 * resolved_share, 3),
            "cult_share",
            round(100 * cult_share, 3),
            flush=True,
        )
    lines = [
        "run\tplatform\tbefore_minimap2_resolved_pct\tbefore_minimap2_cult_abundance_pct"
        "\tafter_sylph_resolved_abundance_pct\tafter_sylph_cult_abundance_pct\tuhgg_genomes_detected\tseconds\tmax_rss_kb"
    ]
    for row in summary:
        if row.get("status") != "ok":
            lines.append(f"{row['run_accession']}\t\tFAILED\t{row.get('error','')}")
            continue
        before = row["before_minimap2_17refseq"]
        after = row["after_sylph_uhgg_v2"]
        lines.append(
            "\t".join(
                [
                    row["run_accession"],
                    row["platform"],
                    f"{100 * (before['fraction_resolved_species'] or 0):.4f}",
                    f"{100 * (before['fraction_abundance_culturomics_species'] or 0):.4f}",
                    f"{100 * after['resolved_sequence_abundance']:.4f}",
                    f"{100 * after['culturomics_sequence_abundance']:.4f}",
                    str(after["uhgg_genomes_detected"]),
                    str(row.get("runtime_seconds") or ""),
                    str(row.get("max_rss_kb") or ""),
                ]
            )
        )
    (RESULTS / "shotgun_sylph_before_after.tsv").write_text("\n".join(lines) + "\n")
    no_baseline = sum(1 for row in novelty.values() if str(row.get("has_baseline_95")).lower() != "true")
    print("cult genomes without UHGG 95% neighbor", no_baseline, "of", len(novelty), flush=True)


if __name__ == "__main__":
    main()
