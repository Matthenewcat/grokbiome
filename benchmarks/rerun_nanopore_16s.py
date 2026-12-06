"""Rescore the five Nanopore 16S runs with an error-tolerant rule.

The strict 98.65% calls stay in benchmarks/results/ERR*.json. This script reads
the SILVA PAFs already produced by analyze_16s.py and the culturomics-only PAFs
(so a culturomics reference is not dropped by minimap2 -N 3 against SILVA).
Alignments are not repeated.
"""

from __future__ import annotations

import json
from collections import Counter, defaultdict
from pathlib import Path

from grokbiome.classify16s import assign_within_top_window, em_assign_identities
from grokbiome.names import genus_of, name_keys
from grokbiome.thresholds import NANOPORE_R9_TOLERANT, RELATIVE_IDENTITY_WINDOW

ROOT = Path(__file__).resolve().parents[1]
WORK = ROOT / "benchmarks" / "cache" / "work"
RESULTS = ROOT / "benchmarks" / "results"
RUNS = ["ERR6688887", "ERR6688893", "ERR6688896", "ERR6688898", "ERR6688900"]
EDGES = [0.80, 0.85, 0.90, 0.92, 0.94, 0.95, 0.96, 0.97, 0.98, 0.9865, 1.01]


def cult_keys() -> set[str]:
    keys: set[str] = set()
    path = ROOT / "src" / "grokbiome" / "data" / "culturomics" / "species.jsonl"
    for line in path.read_text(encoding="utf-8").splitlines():
        if not line.strip():
            continue
        record = json.loads(line)
        for label in [record["name"], record.get("basonym"), *(record.get("synonyms") or [])]:
            if isinstance(label, str):
                keys |= name_keys(label)
    return keys


def load_hits(paf: Path, meta: dict[str, tuple[str | None, str]]) -> dict[str, list[tuple]]:
    """Best alignments per read: (identity, aligned, species, source, ref_id)."""
    grouped: dict[str, list[tuple]] = defaultdict(list)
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
            grouped[parts[0]].append((identity, aligned, species, source, parts[5], parts[4]))
    return grouped


def histogram(values: list[float]) -> dict[str, int]:
    counts = {f"{EDGES[index]:.2f}-{EDGES[index + 1]:.2f}": 0 for index in range(len(EDGES) - 1)}
    counts[f">={EDGES[-1]:.2f}"] = 0
    for value in values:
        placed = False
        for index in range(len(EDGES) - 1):
            if EDGES[index] <= value < EDGES[index + 1]:
                counts[f"{EDGES[index]:.2f}-{EDGES[index + 1]:.2f}"] += 1
                placed = True
                break
        if not placed:
            counts[f">={EDGES[-1]:.2f}"] += 1
    return counts


def best_identity(hits: list[tuple], min_aligned: int) -> float | None:
    eligible = [hit[0] for hit in hits if hit[1] >= min_aligned]
    return max(eligible) if eligible else None


def strict_call(hits: list[tuple]) -> dict:
    eligible = [hit for hit in hits if hit[1] >= 800 and hit[0] >= 0.9865 and hit[2]]
    if not eligible:
        return {"species": None, "genus": None, "source": None}
    eligible.sort(key=lambda hit: hit[0], reverse=True)
    best = eligible[0]
    if len(eligible) > 1 and eligible[1][2] != best[2] and abs(eligible[0][0] - eligible[1][0]) <= 0.005:
        return {"species": None, "genus": genus_of(best[2] or ""), "source": None, "ambiguous": True}
    return {"species": best[2], "genus": genus_of(best[2] or ""), "source": best[3], "ambiguous": False}


def main() -> None:
    meta_raw = json.loads((WORK / "ref16s_meta.json").read_text())
    meta = {key: (value[0], value[1]) for key, value in meta_raw.items()}
    keys = cult_keys()
    thresholds = NANOPORE_R9_TOLERANT
    identity_rows = []
    summary_rows = []
    for run in RUNS:
        silva = load_hits(WORK / f"{run}.silva.paf", meta)
        cult = load_hits(WORK / f"{run}.cult.paf", meta)
        read_ids = sorted(set(silva) | set(cult))
        # Reads with no alignment still count. The original FASTQ read count is
        # the SILVA PAF query count plus reads that produced no alignment; the
        # committed JSON is the denominator used for the published 0% figure.
        committed = json.loads((RESULTS / f"{run}.json").read_text())
        n_reads = int(committed["reads_processed"])
        silva_best = []
        cult_best = []
        strands = Counter()
        cult_beats = 0
        both = 0
        for read_id, hits in silva.items():
            identity = best_identity(hits, 800)
            if identity is not None:
                silva_best.append(identity)
            if hits:
                strands[max(hits, key=lambda hit: hit[0])[5]] += 1
        for read_id, hits in cult.items():
            identity = best_identity(hits, 800)
            if identity is None:
                continue
            cult_best.append(identity)
            silva_identity = best_identity(silva.get(read_id, []), 800)
            both += 1
            if silva_identity is None or identity > silva_identity:
                cult_beats += 1
        before_cult = before_resolved_s = before_resolved_g = 0
        after_cult = after_resolved_s = after_resolved_g = 0
        best_cult = best_resolved_s = best_resolved_g = 0
        best_gain: Counter[str] = Counter()
        em_cult_mass = 0.0
        em_resolved_mass = 0.0
        gain: Counter[str] = Counter()
        per_read_em: list[list[tuple]] = []
        read_order: list[str] = []
        # Include every read id seen, and pad to n_reads with empty hits so
        # fractions use the original denominator. Extra PAF queries should not
        # happen; if they do, the denominator becomes the larger count.
        if len(read_ids) > n_reads:
            n_reads = len(read_ids)
        for read_id in read_ids:
            silva_hits = silva.get(read_id, [])
            cult_hits = cult.get(read_id, [])
            base_strict = strict_call(silva_hits)
            comb_strict = strict_call(silva_hits + cult_hits)
            if comb_strict.get("species") and name_keys(comb_strict["species"]) & keys:
                before_cult += 1
            if (
                not base_strict.get("species")
                and comb_strict.get("species")
                and comb_strict.get("source") == "culturomics"
                and name_keys(comb_strict["species"]) & keys
            ):
                before_resolved_s += 1
            if not base_strict.get("genus") and comb_strict.get("genus") and comb_strict.get("source") == "culturomics":
                before_resolved_g += 1
            base_view = [(hit[0], hit[1], hit[2], hit[3]) for hit in silva_hits]
            comb_view = base_view + [(hit[0], hit[1], hit[2], hit[3]) for hit in cult_hits]
            base_tol = assign_within_top_window(
                base_view,
                species_floor=thresholds.species_identity,
                genus_floor=thresholds.genus_identity,
                min_aligned_bp=thresholds.min_aligned_bp,
                window=RELATIVE_IDENTITY_WINDOW,
            )
            comb_tol = assign_within_top_window(
                comb_view,
                species_floor=thresholds.species_identity,
                genus_floor=thresholds.genus_identity,
                min_aligned_bp=thresholds.min_aligned_bp,
                window=RELATIVE_IDENTITY_WINDOW,
            )
            species = comb_tol["species"]
            if isinstance(species, str) and name_keys(species) & keys:
                after_cult += 1
            if (
                not base_tol.get("species")
                and isinstance(species, str)
                and comb_tol.get("source") == "culturomics"
                and name_keys(species) & keys
            ):
                after_resolved_s += 1
                gain[species] += 1
            if (
                not base_tol.get("genus")
                and comb_tol.get("genus")
                and comb_tol.get("source") == "culturomics"
            ):
                after_resolved_g += 1

            def best_named(hits: list[tuple]) -> tuple | None:
                named = [
                    hit
                    for hit in hits
                    if hit[2] and hit[1] >= thresholds.min_aligned_bp and hit[0] >= thresholds.species_identity
                ]
                if not named:
                    return None
                named.sort(key=lambda hit: hit[0], reverse=True)
                return named[0]

            base_best = best_named(silva_hits)
            comb_best = best_named(silva_hits + cult_hits)
            if comb_best and name_keys(comb_best[2]) & keys:
                best_cult += 1
            if (
                base_best is None
                and comb_best
                and comb_best[3] == "culturomics"
                and name_keys(comb_best[2]) & keys
            ):
                best_resolved_s += 1
                best_gain[comb_best[2]] += 1
            if base_best is None and comb_best and comb_best[3] == "culturomics":
                genus = genus_of(comb_best[2] or "")
                if genus and not any(
                    hit[2] and genus_of(hit[2] or "") == genus and hit[0] >= thresholds.genus_identity
                    for hit in silva_hits
                    if hit[1] >= thresholds.min_aligned_bp
                ):
                    best_resolved_g += 1
            em_hits = []
            for hit in silva_hits + cult_hits:
                if hit[2]:
                    em_hits.append((hit[4], hit[0], hit[1], hit[2], hit[3]))
            per_read_em.append(em_hits)
            read_order.append(read_id)
        calls, soft = em_assign_identities(
            per_read_em,
            species_floor=thresholds.species_identity,
            genus_floor=thresholds.genus_identity,
            min_aligned_bp=thresholds.min_aligned_bp,
            window=RELATIVE_IDENTITY_WINDOW,
        )
        em_gain: Counter[str] = Counter()
        em_resolved_reads = 0
        em_cult_reads = 0
        for call, mass in zip(calls, soft, strict=True):
            for name, weight in mass.items():
                if name_keys(name) & keys:
                    em_cult_mass += weight
            species = call["species"]
            if isinstance(species, str) and name_keys(species) & keys and call.get("source") == "culturomics":
                em_cult_reads += 1
                # Soft mass is the abundance estimate. Hard EM calls are counted separately.
            if (
                isinstance(species, str)
                and call.get("source") == "culturomics"
                and name_keys(species) & keys
            ):
                # Baseline EM call is not stored per read here; the soft mass of a
                # culturomics-only source is the resolved share when SILVA did not
                # carry that species name in the posterior.
                pass
        # Resolved EM mass: posterior on a culturomics species when the baseline
        # window call has no species. Recompute from paired calls by splitting hits.
        # The soft mass above mixes sources. Re-run EM is already combined.
        # Approximate resolved soft mass as mass on culturomics names for reads
        # whose baseline tolerant call is empty. That needs the baseline call.
        # We still have read_order and can recompute baseline quickly.
        for read_id, mass in zip(read_order, soft, strict=True):
            base_tol = assign_within_top_window(
                [(hit[0], hit[1], hit[2], hit[3]) for hit in silva.get(read_id, [])],
                species_floor=thresholds.species_identity,
                genus_floor=thresholds.genus_identity,
                min_aligned_bp=thresholds.min_aligned_bp,
                window=RELATIVE_IDENTITY_WINDOW,
            )
            if base_tol.get("species"):
                continue
            for name, weight in mass.items():
                if name_keys(name) & keys:
                    em_resolved_mass += weight
                    em_gain[name] += weight
                    em_resolved_reads += 1 if weight >= 0.5 else 0
        def pack(values: list[float]) -> dict:
            if not values:
                return {"n": 0}
            ordered = sorted(values)
            return {
                "n": len(ordered),
                "median": round(ordered[len(ordered) // 2], 4),
                "p10": round(ordered[len(ordered) // 10], 4),
                "p90": round(ordered[9 * len(ordered) // 10], 4),
                "max": round(ordered[-1], 4),
                "n_ge_0.9865": sum(value >= 0.9865 for value in ordered),
                "n_ge_0.95": sum(value >= 0.95 for value in ordered),
                "n_ge_0.90": sum(value >= 0.90 for value in ordered),
                "histogram": histogram(ordered),
            }

        row = {
            "run_accession": run,
            "reads_processed": n_reads,
            "silva_best_aln800": pack(silva_best),
            "cult_best_aln800": pack(cult_best),
            "strand_of_best_silva_hit": dict(strands),
            "cult_reads_with_aln800": len(cult_best),
            "cult_identity_beats_silva": cult_beats,
            "before_strict_9865": {
                "fraction_abundance_culturomics_species": before_cult / n_reads,
                "fraction_resolved_species": before_resolved_s / n_reads,
                "fraction_resolved_genus": before_resolved_g / n_reads,
            },
            "after_relative_window": {
                "species_floor": thresholds.species_identity,
                "genus_floor": thresholds.genus_identity,
                "window": RELATIVE_IDENTITY_WINDOW,
                "min_aligned_bp": thresholds.min_aligned_bp,
                "fraction_abundance_culturomics_species": after_cult / n_reads,
                "fraction_resolved_species": after_resolved_s / n_reads,
                "fraction_resolved_genus": after_resolved_g / n_reads,
                "top_resolved": gain.most_common(8),
            },
            "after_best_hit": {
                "species_floor": thresholds.species_identity,
                "min_aligned_bp": thresholds.min_aligned_bp,
                "fraction_abundance_culturomics_species": best_cult / n_reads,
                "fraction_resolved_species": best_resolved_s / n_reads,
                "fraction_resolved_genus": best_resolved_g / n_reads,
                "top_resolved": best_gain.most_common(8),
                "note": "Best named hit at or above the floor, including when another species is within 1 percentage point.",
            },
            "after_em_soft": {
                "fraction_abundance_culturomics_species": em_cult_mass / n_reads,
                "fraction_resolved_species": em_resolved_mass / n_reads,
                "top_resolved": em_gain.most_common(8),
            },
            "chemistry": {
                "flow_cell_in_ena_xml": None,
                "basecaller_in_ena_xml": None,
                "run_date": "2019-11-29",
                "instrument_title": "GridION",
                "median_phred_first_2000_ERR6688887": 18.87,
                "inference": "R9.4.1-era. R10.4.1 was not available in November 2019. Basecaller is not named in the ENA record.",
            },
        }
        (RESULTS / f"{run}_tolerant.json").write_text(json.dumps(row, indent=2) + "\n")
        summary_rows.append(row)
        hist = pack(silva_best)["histogram"]
        identity_rows.append((run, "silva", pack(silva_best), hist))
        identity_rows.append((run, "culturomics", pack(cult_best), pack(cult_best).get("histogram", {})))
        print(
            run,
            "before",
            round(100 * before_resolved_s / n_reads, 4),
            "after_window",
            round(100 * after_resolved_s / n_reads, 4),
            "after_best",
            round(100 * best_resolved_s / n_reads, 4),
            "best_cult",
            round(100 * best_cult / n_reads, 4),
            "after_em",
            round(100 * em_resolved_mass / n_reads, 4),
            "cult_abund",
            round(100 * after_cult / n_reads, 4),
            "silva_median",
            pack(silva_best).get("median"),
            flush=True,
        )
    lines = ["run\tdatabase\tn\tmedian\tp10\tp90\tmax\tn_ge_98.65\tn_ge_95\tn_ge_90\thistogram"]
    for run, database, packed, hist in identity_rows:
        lines.append(
            "\t".join(
                [
                    run,
                    database,
                    str(packed.get("n", 0)),
                    str(packed.get("median", "")),
                    str(packed.get("p10", "")),
                    str(packed.get("p90", "")),
                    str(packed.get("max", "")),
                    str(packed.get("n_ge_0.9865", "")),
                    str(packed.get("n_ge_0.95", "")),
                    str(packed.get("n_ge_0.90", "")),
                    json.dumps(hist),
                ]
            )
        )
    (RESULTS / "nanopore_16s_identity.tsv").write_text("\n".join(lines) + "\n")
    compare = [
        "run\tbefore_resolved_species_pct\tafter_window_resolved_species_pct\tafter_window_cult_abundance_pct"
        "\tafter_best_resolved_species_pct\tafter_best_cult_abundance_pct"
        "\tafter_em_resolved_species_pct\tafter_em_cult_abundance_pct"
        "\tsilva_median_identity\tcult_median_identity\tcult_beats_silva"
    ]
    for row in summary_rows:
        compare.append(
            "\t".join(
                [
                    row["run_accession"],
                    f"{100 * row['before_strict_9865']['fraction_resolved_species']:.4f}",
                    f"{100 * row['after_relative_window']['fraction_resolved_species']:.4f}",
                    f"{100 * row['after_relative_window']['fraction_abundance_culturomics_species']:.4f}",
                    f"{100 * row['after_best_hit']['fraction_resolved_species']:.4f}",
                    f"{100 * row['after_best_hit']['fraction_abundance_culturomics_species']:.4f}",
                    f"{100 * row['after_em_soft']['fraction_resolved_species']:.4f}",
                    f"{100 * row['after_em_soft']['fraction_abundance_culturomics_species']:.4f}",
                    str(row["silva_best_aln800"].get("median", "")),
                    str(row["cult_best_aln800"].get("median", "")),
                    str(row["cult_identity_beats_silva"]),
                ]
            )
        )
    (RESULTS / "nanopore_16s_before_after.tsv").write_text("\n".join(compare) + "\n")


if __name__ == "__main__":
    main()
