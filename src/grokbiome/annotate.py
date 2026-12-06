"""Annotate a taxonomic profile. Fractions are computed locally."""

from __future__ import annotations

from grokbiome.culturomics import CulturomicsLibrary
from grokbiome.grok import explain
from grokbiome.names import binomial
from grokbiome.parsers import TaxonCount
from grokbiome.traits import trait_view


def _lookup(library: CulturomicsLibrary, traits: dict[str, dict]):
    def lookup(name: str) -> dict:
        record = library.get(name)
        trait = trait_view(record["name"] if record else name, traits)
        if record is None:
            return {"name": name, "in_culturomics_library": False, "traits": trait}
        return {
            "name": record["name"],
            "in_culturomics_library": True,
            "validation_status": record.get("validation_status") or "unknown",
            "validation_status_verified": bool(record.get("validation_status_verified")),
            "curator_validation_status": record.get("curator_validation_status") or "unknown",
            "ncbi_taxid": record.get("ncbi_taxid"),
            "type_strain": record.get("type_strain"),
            "traits": trait,
        }

    return lookup


def annotate_profile(
    counts: list[TaxonCount],
    library: CulturomicsLibrary,
    traits: dict[str, dict],
    *,
    offline: bool = False,
    model: str | None = None,
) -> dict:
    total = sum(item.abundance for item in counts)
    matched_abundance = 0.0
    taxa = []
    for item in counts:
        record = library.get(item.name)
        matched = record is not None
        if matched:
            matched_abundance += item.abundance
        canonical = record["name"] if record else binomial(item.name)
        trait = trait_view(canonical, traits)
        taxa.append(
            {
                "input_name": item.name,
                "normalized_name": canonical,
                "abundance": item.abundance,
                "abundance_fraction": (item.abundance / total) if total else None,
                "in_culturomics_library": matched,
                "synonym_of": record["name"] if record and binomial(item.name).casefold() != record["name"].casefold() else None,
                "validation_status": (record.get("validation_status") if record else None) or "unknown",
                "validation_status_verified": bool(record and record.get("validation_status_verified")),
                "curator_validation_status": (record.get("curator_validation_status") if record else None) or "unknown",
                "ncbi_taxid": None if record is None else record.get("ncbi_taxid"),
                "type_strain": None if record is None else record.get("type_strain"),
                "rrna_16s_accession": None if record is None else record.get("rrna_16s_accession"),
                "genome_assembly_accession": None if record is None else record.get("genome_assembly_accession"),
                "gram_stain": trait["gram_stain"],
                "oxygen_tolerance": trait["oxygen_tolerance"],
                "habitat_human": trait["habitat_human"],
                "pathogenicity": trait["pathogenicity"],
                "scfa": trait["scfa"],
                "trait_provenance": trait["provenance"],
            }
        )
    result = {
        "input_type": "taxonomic_profile",
        "sample": counts[0].sample if counts else "sample",
        "n_taxa": len(taxa),
        "culturomics_abundance": {
            "fraction_of_abundance": (matched_abundance / total) if total else None,
            "fraction_of_taxa": (sum(1 for taxon in taxa if taxon["in_culturomics_library"]) / len(taxa)) if taxa else None,
            "abundance": matched_abundance,
            "note": "Share of the input abundance whose name matches the culturomics library, including synonyms.",
        },
        "resolved_by_culturomics": None,
        "resolved_note": "Name matching does not estimate sequences resolved by culturomics. Provide 16S, reads, or MAGs for that fraction.",
        "taxa": taxa,
        "disclaimer": "This report is not for clinical decision-making.",
    }
    result["narrative"] = explain(result, _lookup(library, traits), offline=offline, model=model)
    return result
