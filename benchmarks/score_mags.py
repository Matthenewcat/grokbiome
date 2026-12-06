"""Score Illumina MetaBAT2 bins against UHGG v2 representatives and culturomics.

A bin is resolved by culturomics when its best culturomics genome is at least
95% ANI and 50% aligned fraction and no UHGG representative reaches that bar.
"""

from __future__ import annotations

import json
import subprocess
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
WORK = ROOT / "benchmarks" / "cache" / "work"
UHGG = ROOT / "benchmarks" / "cache" / "uhgg_reps"
CULT = ROOT / "benchmarks" / "cache" / "culturomics_genomes"
RESULTS = ROOT / "benchmarks" / "results"
SKANI = "/tmp/tools/skani"
RUNS = ["SRR14860069", "SRR14860070", "SRR14860071", "SRR14860074", "SRR14860174"]


def cult_names() -> dict[str, str]:
    names = {}
    path = ROOT / "src" / "grokbiome" / "data" / "culturomics" / "species.jsonl"
    for line in path.read_text(encoding="utf-8").splitlines():
        if not line.strip():
            continue
        record = json.loads(line)
        if record.get("genome_assembly_accession"):
            names[record["genome_assembly_accession"]] = record["name"]
    return names


def score_run(run: str, names: dict[str, str]) -> dict:
    bin_dir = WORK / f"bins_{run}"
    bins = sorted(bin_dir.glob("*.fa"))
    contigs = WORK / f"megahit_{run}" / "final.contigs.fa"
    assembly_bp = 0
    if contigs.exists():
        length = 0
        with contigs.open() as handle:
            for line in handle:
                if not line.startswith(">"):
                    length += len(line.strip())
        assembly_bp = length
    if not bins:
        return {"run_accession": run, "status": "no_bins", "n_bins": 0, "assembly_bp": assembly_bp}
    out = WORK / "sylph" / f"{run}.mag_ani.tsv"
    out.parent.mkdir(parents=True, exist_ok=True)
    ref_list = WORK / "sylph" / "mag_refs.txt"
    if not ref_list.exists():
        refs = [str(path) for path in sorted(UHGG.glob("*.fna"))]
        refs += [str(path) for path in sorted(CULT.glob("*.fna.gz"))]
        ref_list.write_text("\n".join(refs) + "\n")
    query_list = WORK / "sylph" / f"{run}.bins.txt"
    query_list.write_text("\n".join(str(path) for path in bins) + "\n")
    if not out.exists() or out.stat().st_size == 0:
        subprocess.run(
            [SKANI, "dist", "-t", "4", "--ql", str(query_list), "--rl", str(ref_list), "--min-af", "20", "-o", str(out)],
            check=True,
        )
    best: dict[str, dict] = {}
    with out.open() as handle:
        handle.readline()
        for line in handle:
            parts = line.rstrip("\n").split("\t")
            if len(parts) < 5:
                continue
            ref, query, ani_s, af_ref_s, af_query_s = parts[:5]
            # skani puts the reference list on the Ref side when --rl is used.
            bin_path = query if Path(query).name.startswith("bin") or "bins_" in query else ref
            other = ref if bin_path == query else query
            ani = float(ani_s)
            af = max(float(af_ref_s), float(af_query_s))
            key = Path(bin_path).name
            row = best.setdefault(key, {"uhgg_ani": None, "uhgg_af": None, "uhgg": "", "cult_ani": None, "cult_af": None, "cult": ""})
            accession = Path(other).name.split(".fna")[0]
            if accession.startswith("MGYG"):
                if row["uhgg_ani"] is None or ani > row["uhgg_ani"]:
                    row["uhgg_ani"] = ani
                    row["uhgg_af"] = af
                    row["uhgg"] = accession
            elif accession.startswith("GC"):
                if row["cult_ani"] is None or ani > row["cult_ani"]:
                    row["cult_ani"] = ani
                    row["cult_af"] = af
                    row["cult"] = accession
                    row["cult_species"] = names.get(accession, "")
    resolved = []
    known = []
    for bin_name in [path.name for path in bins]:
        row = best.get(bin_name, {})
        cult_ok = (row.get("cult_ani") or 0) >= 95 and (row.get("cult_af") or 0) >= 50
        uhgg_ok = (row.get("uhgg_ani") or 0) >= 95 and (row.get("uhgg_af") or 0) >= 50
        if cult_ok and not uhgg_ok:
            resolved.append({"bin": bin_name, **row})
        elif uhgg_ok:
            known.append({"bin": bin_name, **row})
    return {
        "run_accession": run,
        "status": "ok",
        "n_bins": len(bins),
        "assembly_bp": assembly_bp,
        "n_resolved_by_culturomics": len(resolved),
        "n_already_in_uhgg": len(known),
        "fraction_resolved": len(resolved) / len(bins),
        "resolved": resolved,
        "known": known,
    }


def main() -> None:
    if len(list(UHGG.glob("*.fna"))) < 4700:
        raise SystemExit("UHGG representatives are not complete")
    names = cult_names()
    rows = [score_run(run, names) for run in RUNS]
    (RESULTS / "illumina_mags_uhgg.json").write_text(json.dumps(rows, indent=2) + "\n")
    lines = ["run\tn_bins\tassembly_bp\tn_resolved_by_culturomics\tn_already_in_uhgg\tfraction_resolved"]
    for row in rows:
        lines.append(
            "\t".join(
                [
                    row["run_accession"],
                    str(row.get("n_bins", 0)),
                    str(row.get("assembly_bp", "")),
                    str(row.get("n_resolved_by_culturomics", "")),
                    str(row.get("n_already_in_uhgg", "")),
                    "" if "fraction_resolved" not in row else f"{100 * row['fraction_resolved']:.2f}",
                ]
            )
        )
    (RESULTS / "illumina_mags_uhgg.tsv").write_text("\n".join(lines) + "\n")
    print("\n".join(lines))


if __name__ == "__main__":
    main()
