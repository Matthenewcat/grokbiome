"""Leave-culturomics-out 16S baseline.

SILVA already contains culturomics deposits. This builds a counterfactual SILVA
with those entries removed, then rescores the ten 16S runs.

Resolved by culturomics: a read has no species call on the filtered reference
and a library species call on full SILVA.
Named by a culturomics-only genus: the full-SILVA species is in a genus whose
only SILVA binomials are library names, and the filtered call has no species.
"""

from __future__ import annotations

import csv
import json
import re
import subprocess
import time
from collections import Counter, defaultdict
from pathlib import Path

from grokbiome.classify16s import assign_within_top_window
from grokbiome.names import genus_of, name_keys  # name_keys still used when scoring reads
from grokbiome.thresholds import (
    NANOPORE_R9_TOLERANT,
    RELATIVE_IDENTITY_WINDOW,
    chemistry_thresholds,
)

ROOT = Path(__file__).resolve().parents[1]
CACHE = ROOT / "benchmarks" / "cache"
WORK = CACHE / "work"
SILVA = WORK / "silva_138.2_nr99.fasta"
FILTERED = WORK / "silva_138.2_nr99.nocult.fasta"
REMOVED = WORK / "silva_removed_ids.txt"
LOG = ROOT / "benchmarks" / "results" / "silva_culturomics_removed.tsv"
RESULTS = ROOT / "benchmarks" / "results"
READS = CACHE / "reads"

STRAIN_RE = re.compile(
    r"\b((?:CSUR|DSM|CECT|ATCC|JCM|LMG|CIP|CCUG|NCTC)\s*[A-Z]*\d+(?:\.\d+)?|Marseille-[A-Z]*\d+)\b",
    re.I,
)
SP_TOKEN = {"sp.", "sp", "bacterium", "bacterium.", "genomosp.", "genomosp"}


def _token(text: str) -> str:
    return re.sub(r"[\s:_-]+", "", text).casefold()


def _exact_binomial(label: str) -> str | None:
    """A two-word name only. Do not shorten 'Yersinia frederiksenii genospecies 2'."""
    text = re.sub(r"[\[\]]", "", label).replace("_", " ")
    text = re.sub(r"^(?:candidatus|ca\.)\s+", "", text.strip(), flags=re.I)
    text = re.sub(r"\s+", " ", text).strip()
    parts = text.split()
    if len(parts) == 2 and parts[1].casefold().rstrip(".") not in {"sp", "bacterium", "genomosp"}:
        return f"{parts[0]} {parts[1]}".casefold()
    return None


def load_library() -> tuple[set[str], set[str], set[str], dict[str, str]]:
    keys: set[str] = set()
    strains: set[str] = set()
    accessions: set[str] = set()
    genus_of_species: dict[str, str] = {}
    path = ROOT / "src" / "grokbiome" / "data" / "culturomics" / "species.jsonl"
    for line in path.read_text(encoding="utf-8").splitlines():
        if not line.strip():
            continue
        record = json.loads(line)
        labels = [record.get("name"), record.get("seed_name"), record.get("basonym"), *(record.get("synonyms") or [])]
        for label in labels:
            if not isinstance(label, str):
                continue
            binomial = _exact_binomial(label)
            if binomial:
                keys.add(binomial)
                genus_of_species.setdefault(binomial, binomial.split()[0])
        for strain in record.get("type_strain") or []:
            if isinstance(strain, str):
                for match in STRAIN_RE.finditer(strain):
                    strains.add(_token(match.group(1)))
                # bare culture numbers already covered; also keep the raw compact token
                strains.add(_token(strain))
        accession = record.get("rrna_16s_accession")
        if isinstance(accession, str) and accession:
            accessions.add(accession.split(".")[0].upper())
    # Drop very short tokens that are not collection numbers.
    strains = {token for token in strains if len(token) >= 5}
    return keys, strains, accessions, genus_of_species


def header_fields(header: str) -> tuple[str, str, str | None, str | None]:
    raw = header[1:].strip()
    seq_id = raw.split()[0]
    accession = seq_id.split(".")[0].upper()
    taxonomy = raw[len(seq_id) :].strip()
    fields = [part.strip() for part in taxonomy.split(";") if part.strip()]
    organism = fields[-1] if fields else ""
    genus = fields[-2] if len(fields) >= 2 else (organism.split()[0] if organism else None)
    species = None
    cleaned = re.sub(r"\s+strain\b.*$", "", organism, flags=re.I).strip()
    parts = cleaned.split()
    if len(parts) >= 2 and parts[1].casefold().rstrip(".") not in {"sp", "bacterium", "genomosp"}:
        species = f"{parts[0]} {parts[1]}".casefold()
    return seq_id, accession, species, genus


def decide_removals() -> tuple[set[str], dict[str, int], set[str]]:
    keys, strains, accessions, _genus_map = load_library()
    # First pass: species/strain/accession hits, and binomials per genus.
    per_species: Counter[str] = Counter()
    genus_binomials: dict[str, set[str]] = defaultdict(set)
    headers: list[tuple[str, str, str | None, str | None, set[str]]] = []
    submitter_hits = 0
    with SILVA.open() as handle:
        for line in handle:
            if not line.startswith(">"):
                continue
            seq_id, accession, species, genus = header_fields(line)
            strain_hits = {_token(match.group(1)) for match in STRAIN_RE.finditer(line)}
            if re.search(r"URMITE|IHU Mediterranee|IHU Méditerranée|Méditerranée Infection", line, re.I):
                submitter_hits += 1
            if species and genus:
                genus_binomials[genus].add(species)
            headers.append((seq_id, accession, species, genus, strain_hits))
    library_genera = {name.split()[0].casefold() for name in keys}
    cult_only_genera = set()
    for genus, binomials in genus_binomials.items():
        if genus.casefold() not in library_genera or not binomials:
            continue
        if {name.casefold() for name in binomials} <= keys:
            cult_only_genera.add(genus)
    # A library genus with no SILVA binomial at all is still culturomics-created
    # if every SILVA label under that genus is non-binomial. Those are added when
    # the genus is in the library and SILVA has the genus but no outside species.
    genera_seen = {item[3] for item in headers if item[3]}
    genera_seen_cf = {genus.casefold(): genus for genus in genera_seen}
    binomial_genera_cf = {genus.casefold() for genus in genus_binomials}
    for genus_cf in library_genera:
        if genus_cf in genera_seen_cf and genus_cf not in binomial_genera_cf:
            cult_only_genera.add(genera_seen_cf[genus_cf])
    removed: set[str] = set()
    reason_counts: Counter[str] = Counter()
    for seq_id, accession, species, genus, strain_hits in headers:
        reason = None
        if accession in accessions:
            reason = species or accession
        elif species and species in keys:
            reason = species
        elif strain_hits & strains:
            reason = species or ("strain:" + next(iter(strain_hits & strains)))
        elif genus in cult_only_genera:
            reason = species or f"genus:{genus}"
        if reason:
            removed.add(seq_id)
            per_species[reason] += 1
            reason_counts[reason] += 1
    print(
        "headers",
        len(headers),
        "removed",
        len(removed),
        "cult_only_genera",
        len(cult_only_genera),
        "submitter_string_hits",
        submitter_hits,
        flush=True,
    )
    LOG.parent.mkdir(parents=True, exist_ok=True)
    with LOG.open("w", newline="") as handle:
        writer = csv.writer(handle, delimiter="\t")
        writer.writerow(["species_or_reason", "silva_entries_removed", "cult_only_genus"])
        for reason, count in per_species.most_common():
            genus = reason.split()[0] if reason.startswith(tuple(cult_only_genera)) or reason.startswith("genus:") else ""
            writer.writerow([reason, count, "yes" if reason.split()[0] in cult_only_genera or reason.startswith("genus:") else "no"])
    (WORK / "silva_cult_only_genera.txt").write_text("\n".join(sorted(cult_only_genera)) + "\n")
    return removed, dict(per_species), cult_only_genera


def write_filtered(removed: set[str]) -> None:
    if FILTERED.exists() and FILTERED.stat().st_size > 100_000_000:
        print("filtered fasta exists", FILTERED.stat().st_size, flush=True)
        return
    keep = True
    with SILVA.open() as source, FILTERED.open("w") as dest, REMOVED.open("w") as dropped:
        for line in source:
            if line.startswith(">"):
                seq_id = line[1:].split()[0]
                keep = seq_id not in removed
                if not keep:
                    dropped.write(seq_id + "\n")
            if keep:
                dest.write(line)
    print("wrote", FILTERED, FILTERED.stat().st_size, flush=True)


def map_reads(ref: Path, reads: Path, paf: Path, preset: str) -> dict:
    if paf.exists() and paf.stat().st_size > 0:
        return {"seconds": None, "max_rss_kb": None, "reused": True}
    start = time.perf_counter()
    with paf.open("w") as stdout:
        proc = subprocess.Popen(
            ["minimap2", "-x", preset, "-c", "-N", "3", "-t", "4", str(ref), str(reads)],
            stdout=stdout,
            stderr=subprocess.DEVNULL,
        )
        peak = 0
        while proc.poll() is None:
            status = Path(f"/proc/{proc.pid}/status")
            try:
                for row in status.read_text().splitlines():
                    if row.startswith("VmHWM:"):
                        peak = max(peak, int(row.split()[1]))
            except FileNotFoundError:
                pass
            time.sleep(0.4)
    if proc.returncode != 0:
        raise RuntimeError(f"minimap2 failed {reads.name} {proc.returncode}")
    return {"seconds": round(time.perf_counter() - start, 1), "max_rss_kb": peak or None, "reused": False}


def load_paf(path: Path, meta: dict[str, tuple[str | None, str]]) -> dict[str, list[tuple]]:
    grouped: dict[str, list[tuple]] = defaultdict(list)
    with path.open() as handle:
        for line in handle:
            parts = line.split("\t")
            if len(parts) < 12:
                continue
            aligned = int(parts[10])
            if aligned <= 0:
                continue
            identity = int(parts[9]) / aligned
            species, source = meta.get(parts[5], (None, "baseline"))
            grouped[parts[0]].append((identity, aligned, species, source))
    return grouped


def call_hits(hits: list[tuple], species_floor: float, genus_floor: float, min_aligned: int, window: float) -> dict:
    view = [(hit[0], hit[1], hit[2], hit[3]) for hit in hits]
    return assign_within_top_window(
        view,
        species_floor=species_floor,
        genus_floor=genus_floor,
        min_aligned_bp=min_aligned,
        window=window,
    )


def score_sample(run: str, full: dict, filtered: dict, keys: set[str], cult_genera: set[str], n_reads: int, mode: str, floor: float, genus_floor: float, min_bp: int, window: float) -> dict:
    resolved = named = cult_full = 0
    gain: Counter[str] = Counter()
    read_ids = set(full) | set(filtered)
    for read_id in read_ids:
        left = call_hits(filtered.get(read_id, []), floor, genus_floor, min_bp, window)
        right = call_hits(full.get(read_id, []), floor, genus_floor, min_bp, window)
        species = right.get("species")
        if isinstance(species, str) and name_keys(species) & keys:
            cult_full += 1
            genus = genus_of(species)
            if not left.get("species"):
                resolved += 1
                gain[species] += 1
                if genus in cult_genera:
                    named += 1
    return {
        "mode": mode,
        "species_floor": floor,
        "reads": n_reads,
        "fraction_full_silva_library_species": cult_full / n_reads,
        "fraction_resolved_by_culturomics": resolved / n_reads,
        "fraction_named_by_culturomics_genus": named / n_reads,
        "top_resolved": gain.most_common(8),
    }


def main() -> None:
    keys, _strains, _accessions, _gmap = load_library()
    removed, per_species, cult_genera = decide_removals()
    write_filtered(removed)
    meta_raw = json.loads((WORK / "ref16s_meta.json").read_text())
    meta = {key: (value[0], value[1]) for key, value in meta_raw.items()}
    # Species labels for SILVA ids that the old meta left blank are filled from the header.
    samples = json.loads((ROOT / "benchmarks" / "samples_16s.json").read_text())
    summary = []
    for sample in samples:
        run = sample["run_accession"]
        reads = READS / sample["fastq"]
        preset = "sr" if sample["platform"] == "illumina" else "map-ont"
        print("map", run, flush=True)
        info = map_reads(FILTERED, reads, WORK / f"{run}.nocult.paf", preset)
        committed = json.loads((RESULTS / f"{run}.json").read_text())
        n_reads = int(committed["reads_processed"])
        full = load_paf(WORK / f"{run}.silva.paf", meta)
        filtered = load_paf(WORK / f"{run}.nocult.paf", meta)
        if sample["platform"] == "illumina":
            thresholds = chemistry_thresholds("illumina")
            modes = [("strict", thresholds.species_identity, thresholds.genus_identity, thresholds.min_aligned_bp, 0.005)]
        else:
            tolerant = NANOPORE_R9_TOLERANT
            modes = [
                ("strict-9865", 0.9865, 0.945, 800, 0.005),
                ("r9-tolerant", tolerant.species_identity, tolerant.genus_identity, tolerant.min_aligned_bp, RELATIVE_IDENTITY_WINDOW),
            ]
        rows = [
            score_sample(run, full, filtered, keys, cult_genera, n_reads, name, floor, genus_floor, min_bp, window)
            for name, floor, genus_floor, min_bp, window in modes
        ]
        out = {"run_accession": run, "platform": sample["platform"], "map": info, "scores": rows}
        (RESULTS / f"{run}_nocult.json").write_text(json.dumps(out, indent=2) + "\n")
        summary.append(out)
        for row in rows:
            print(
                run,
                row["mode"],
                "resolved",
                round(100 * row["fraction_resolved_by_culturomics"], 4),
                "named_genus",
                round(100 * row["fraction_named_by_culturomics_genus"], 4),
                "library_on_full",
                round(100 * row["fraction_full_silva_library_species"], 4),
                flush=True,
            )
    lines = ["run\tplatform\tmode\tresolved_by_culturomics_pct\tnamed_by_culturomics_genus_pct\tlibrary_species_on_full_silva_pct"]
    for item in summary:
        for row in item["scores"]:
            lines.append(
                "\t".join(
                    [
                        item["run_accession"],
                        item["platform"],
                        row["mode"],
                        f"{100 * row['fraction_resolved_by_culturomics']:.4f}",
                        f"{100 * row['fraction_named_by_culturomics_genus']:.4f}",
                        f"{100 * row['fraction_full_silva_library_species']:.4f}",
                    ]
                )
            )
    (RESULTS / "16s_leave_culturomics_out.tsv").write_text("\n".join(lines) + "\n")
    # sanity names
    for name in ["oceanobacillus massiliensis", "romboutsia timonensis", "alistipes senegalensis"]:
        print("sanity", name, "removed_entries", per_species.get(name, 0), flush=True)


if __name__ == "__main__":
    main()
