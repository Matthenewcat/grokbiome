"""Write markdown, JSON, and CSV reports. Numeric sections are copied from the computed object."""

from __future__ import annotations

import csv
import json
from pathlib import Path


def write_json(result: dict, path: Path) -> None:
    path.write_text(json.dumps(result, indent=2, ensure_ascii=False) + "\n")


def _pct(value: object) -> str:
    if value is None:
        return "unknown"
    return f"{float(value):.2%}"


def to_markdown(result: dict) -> str:
    lines = ["# grokbiome report", ""]
    lines.append(f"Input: {result.get('input_type') or result.get('mode')}")
    if result.get("platform"):
        lines.append(f"Platform: {result['platform']} ({result.get('chemistry', '')})")
    if result.get("region"):
        lines.append(f"16S region label: {result['region']}")
    lines.append("")
    abundance = result.get("culturomics_abundance") or {}
    if abundance:
        lines.append("## Culturomics abundance")
        fraction = abundance.get("fraction_of_abundance", abundance.get("fraction_of_reads"))
        lines.append(f"Fraction: {_pct(fraction)}")
        if abundance.get("fraction_of_taxa") is not None:
            lines.append(f"Fraction of taxa: {_pct(abundance['fraction_of_taxa'])}")
        if abundance.get("note"):
            lines.append(abundance["note"])
        lines.append("")
    resolved = result.get("resolved_by_culturomics")
    if resolved:
        lines.append("## Resolved by culturomics")
        if "species" in resolved:
            species = resolved["species"]
            lines.append(f"Species, by reads: {_pct(species.get('fraction_of_reads'))}")
            lines.append(f"Species, by sequences/ASVs: {_pct(species.get('fraction_of_sequences'))}")
            lines.append(f"Genus, by reads: {_pct(resolved['genus'].get('fraction_of_reads'))}")
            lines.append(f"Genus, by sequences/ASVs: {_pct(resolved['genus'].get('fraction_of_sequences'))}")
            lines.append("")
            lines.append("| Culturomics species | Reads gained | ASVs gained |")
            lines.append("| --- | ---: | ---: |")
            for row in species.get("by_taxon") or []:
                lines.append(f"| {row['name']} | {row['reads']} | {row['sequences']} |")
        else:
            lines.append(f"By reads: {_pct(resolved.get('fraction_of_reads'))}")
            lines.append(f"By bases: {_pct(resolved.get('fraction_of_bases'))}")
            if result.get("fraction_resolved") is not None:
                lines.append(f"MAGs: {_pct(result.get('fraction_resolved'))}")
        if resolved.get("definition"):
            lines.append("")
            lines.append(resolved["definition"])
        lines.append("")
    if result.get("by_mimag_quality"):
        lines.append("## MAGs by MIMAG quality")
        lines.append("| Quality | MAGs | Resolved | Abundance-weighted |")
        lines.append("| --- | ---: | ---: | ---: |")
        for quality, row in result["by_mimag_quality"].items():
            lines.append(
                f"| {quality} | {row['n_mags']} | {_pct(row['fraction_resolved'])} | "
                f"{_pct(row['fraction_resolved_abundance_weighted'])} |"
            )
        lines.append("")
        lines.append("| MAG | Status | Best hit | ANI | Aligned fraction | Quality |")
        lines.append("| --- | --- | --- | ---: | ---: | --- |")
        for row in result.get("mags") or []:
            ani = "unknown" if row["ani"] is None else f"{row['ani']:.3f}"
            aligned = "unknown" if row["aligned_fraction"] is None else f"{row['aligned_fraction']:.3f}"
            lines.append(
                f"| {row['mag_id']} | {row['status']} | {row['best_hit'] or ''} | {ani} | {aligned} | {row['quality']} |"
            )
        lines.append("")
    if result.get("taxa"):
        lines.append("## Taxa")
        lines.append("| Input | Normalized | Abundance | Culturomics | Validation | Gram | Oxygen | Habitat |")
        lines.append("| --- | --- | ---: | --- | --- | --- | --- | --- |")
        for taxon in result["taxa"]:
            status = taxon["validation_status"]
            if not taxon["validation_status_verified"] and taxon["curator_validation_status"] != "unknown":
                status = f"{taxon['curator_validation_status']} (curator record, not re-verified)"
            lines.append(
                f"| {taxon['input_name']} | {taxon['normalized_name']} | {taxon['abundance']} | "
                f"{'yes' if taxon['in_culturomics_library'] else 'no'} | {status} | "
                f"{taxon['gram_stain']} | {taxon['oxygen_tolerance']} | {taxon['habitat_human']} |"
            )
        lines.append("")
    narrative = result.get("narrative") or {}
    if narrative:
        lines.append("## Narrative")
        lines.append(f"Source: {narrative.get('source')}")
        lines.append("")
        lines.append(narrative.get("summary") or "")
        lines.append("")
        lines.append(narrative.get("culturomics_interpretation") or "")
        lines.append("")
    lines.append("## Disclaimer")
    lines.append(result.get("disclaimer") or "This report is not for clinical decision-making.")
    lines.append("")
    return "\n".join(lines)


def write_markdown(result: dict, path: Path) -> None:
    path.write_text(to_markdown(result))


def write_csv(result: dict, path: Path) -> None:
    rows = result.get("taxa") or result.get("mags") or result.get("reads") or result.get("sequences") or []
    if not rows:
        path.write_text("")
        return
    fieldnames = list(rows[0].keys())
    with path.open("w", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=fieldnames, extrasaction="ignore")
        writer.writeheader()
        for row in rows:
            flat = {}
            for key, value in row.items():
                flat[key] = json.dumps(value) if isinstance(value, (list, dict)) else value
            writer.writerow(flat)


def write_reports(result: dict, out: Path) -> None:
    if out.suffix == ".md":
        write_markdown(result, out)
        write_json(result, out.with_suffix(".json"))
        write_csv(result, out.with_suffix(".csv"))
        return
    if out.suffix == ".json":
        write_json(result, out)
        write_markdown(result, out.with_suffix(".md"))
        write_csv(result, out.with_suffix(".csv"))
        return
    if out.suffix == ".csv":
        write_csv(result, out)
        write_json(result, out.with_suffix(".json"))
        write_markdown(result, out.with_suffix(".md"))
        return
    out.mkdir(parents=True, exist_ok=True)
    write_markdown(result, out / "report.md")
    write_json(result, out / "report.json")
    write_csv(result, out / "report.csv")
