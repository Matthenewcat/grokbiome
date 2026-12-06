"""Integrity checks for the bundled culturomics reference."""

import csv
import json
import re
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
DATA = ROOT / "src" / "grokbiome" / "data"
SPECIES = DATA / "culturomics" / "species.jsonl"
ACC = re.compile(r"^(?:[A-Z]{1,3}_?\d{5,8}|[A-Z]{4,6}\d{8,})$")
ASSEMBLY = re.compile(r"^GC[AF]_\d+\.\d+$")
FORBIDDEN = {"identifiant", "preuves_IHU", "categorie_METAGX", "doublon", "METAGX", "souche_type_METAGX"}


def _records():
    return [json.loads(line) for line in SPECIES.read_text().splitlines() if line.strip()]


def test_library_has_seed_additions_and_no_internal_columns():
    records = _records()
    names = {record["name"] for record in records}
    assert len(records) >= 572
    assert len(names) == len(records)
    assert "Neobacillus camarae" in names
    assert "Pseudomonas senegalensis" in names
    assert "Pseudomonas millioni" in names
    assert "Clostridium niakharense" in names
    assert "Sporosarcina massiliensis" not in names
    additions = [record for record in records if record["included_because"] == "literature_addition_2026"]
    assert {record["name"] for record in additions} == {
        "Neobacillus camarae",
        "Pseudomonas senegalensis",
        "Pseudomonas millioni",
        "Clostridium niakharense",
    }
    by_name = {record["name"]: record for record in records}
    neo = by_name["Neobacillus camarae"]
    assert neo["validation_status"] == "validly published"
    assert neo["validation_list"] == "Validation List no. 232"
    assert neo["validation_list_doi"] == "10.1099/ijsem.0.007303"
    assert neo["validation_status_verified"] is True
    assert neo["genome_assembly_accession"]
    assert ASSEMBLY.match(neo["genome_assembly_accession"])
    pseudo = by_name["Pseudomonas senegalensis"]
    assert pseudo["validation_status"] == "effectively published, not validly published"
    assert pseudo["genome_wgs_accession"].startswith("JBUCKV")
    assert by_name["Pseudomonas millioni"]["protologue_doi"] == "10.1016/j.nmni.2026.101846"
    clostridium = by_name["Clostridium niakharense"]
    assert clostridium["validation_status"] == "preprint (not yet effectively published)"
    assert clostridium["protologue_doi"] == "10.21203/rs.3.rs-11088235/v1"
    assert clostridium["genome_wgs_accession"].startswith("JBSVQM")
    allo = by_name["Allofournierella massiliensis"]
    assert "Fournierella massiliensis" in allo["synonyms"] or allo.get("basonym") == "Fournierella massiliensis"
    assert allo["basonym_status"] == "validly published, illegitimate name"
    assert allo["rrna_16s_accession"] == "LN846908"
    millionella = by_name["Millionella massiliensis"]
    assert millionella["validation_status"] == "effectively published, not validly published"
    assert millionella["protologue_doi"] == "10.1016/j.nmni.2016.11.016"
    assert "pioneer" in (millionella.get("etymology") or "")
    for record in records:
        blob = json.dumps(record)
        for forbidden in FORBIDDEN:
            assert forbidden not in record
        assert "METAGX" not in blob
        if record.get("rrna_16s_accession"):
            assert ACC.match(record["rrna_16s_accession"])
        if record.get("genome_assembly_accession"):
            assert ASSEMBLY.match(record["genome_assembly_accession"])
        assert record["name"]
        assert record.get("retrieved")


def test_qc_tables_match_the_library():
    records = _records()
    with (DATA / "qc" / "culturomics_genome_qc.tsv").open() as handle:
        qc_rows = list(csv.DictReader(handle, delimiter="\t"))
    with (DATA / "qc" / "poor_quality_genomes.tsv").open() as handle:
        poor_rows = list(csv.DictReader(handle, delimiter="\t"))
    with (DATA / "qc" / "no_public_genome.tsv").open() as handle:
        missing = list(csv.DictReader(handle, delimiter="\t"))
    genomes = [record for record in records if record.get("genome_assembly_accession")]
    assert len(qc_rows) == len(genomes)
    assert {row["species"] for row in poor_rows} <= {row["species"] for row in qc_rows}
    assert len(missing) + len(qc_rows) == len(records)
    for row in qc_rows:
        if row["checkm_completeness"]:
            assert float(row["checkm_completeness"]) <= 100
        if row["total_length_bp"]:
            assert int(row["total_length_bp"]) > 100000
    assert all(row["poor_quality"] in {"True", "true", "1"} or row["reasons"] for row in poor_rows)
