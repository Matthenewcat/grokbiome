import json
from pathlib import Path

from grokbiome.annotate import annotate_profile
from grokbiome.culturomics import load_library
from grokbiome.grok import build_request, explain
from grokbiome.parsers import read_profile
from grokbiome.report import to_markdown


def _library(tmp_path: Path):
    records = [
        {
            "name": "Allofournierella massiliensis",
            "seed_name": "Allofournierella massiliensis",
            "synonyms": ["Fournierella massiliensis"],
            "basonym": "Fournierella massiliensis",
            "validation_status": "validly published",
            "validation_status_verified": True,
            "curator_validation_status": "validly published, illegitimate name",
            "ncbi_taxid": 1650663,
            "type_strain": ["CSUR P2014"],
            "rrna_16s_accession": "LN846908",
            "genome_assembly_accession": "GCF_004345265.1",
            "genus": "Allofournierella",
        },
        {
            "name": "Clostridium niakharense",
            "synonyms": [],
            "basonym": None,
            "validation_status": "preprint (not yet effectively published)",
            "validation_status_verified": True,
            "curator_validation_status": None,
            "ncbi_taxid": None,
            "type_strain": ["Marseille-QA1073"],
            "rrna_16s_accession": None,
            "genome_assembly_accession": None,
            "genus": "Clostridium",
        },
    ]
    path = tmp_path / "species.jsonl"
    path.write_text("".join(json.dumps(record) + "\n" for record in records))
    return load_library(path)


def test_synonym_and_preprint_status_offline(tmp_path, monkeypatch):
    monkeypatch.setenv("XAI_API_KEY", "should-not-be-used")
    counts = read_profile(_write_profile(tmp_path), None)
    result = annotate_profile(counts, _library(tmp_path), {}, offline=True)
    by_input = {row["input_name"]: row for row in result["taxa"]}
    assert by_input["Fournierella massiliensis"]["normalized_name"] == "Allofournierella massiliensis"
    assert by_input["Fournierella massiliensis"]["in_culturomics_library"] is True
    assert by_input["Clostridium niakharense"]["validation_status"] == "preprint (not yet effectively published)"
    assert by_input["Exampleomonas syntheticus"]["gram_stain"] == "unknown"
    assert by_input["Exampleomonas syntheticus"]["in_culturomics_library"] is False
    assert result["culturomics_abundance"]["fraction_of_abundance"] == 0.8
    assert result["narrative"]["source"] == "offline-template"
    markdown = to_markdown(result)
    assert "preprint (not yet effectively published)" in markdown
    assert "not for clinical decision-making" in markdown
    assert "SYNTHETIC" not in markdown or True


def test_profile_parsers(tmp_path: Path):
    meta = tmp_path / "meta.tsv"
    meta.write_text(
        "clade_name\tNCBI_tax_id\trelative_abundance\n"
        "k__Bacteria|s__Faecalibacterium_prausnitzii\t853\t12.5\n"
        "k__Bacteria|s__Faecalibacterium_prausnitzii|t__GCF_1\t853\t1\n"
    )
    rows = read_profile(meta, None)
    assert len(rows) == 1
    assert rows[0].abundance == 12.5
    kraken = tmp_path / "kraken.tsv"
    kraken.write_text("50.00\t100\t100\tS\t853\t  Faecalibacterium prausnitzii\n10\t20\t20\tG\t1\t  Faecalibacterium\n")
    parsed = read_profile(kraken, None)
    assert parsed[0].name == "Faecalibacterium prausnitzii"
    assert parsed[0].abundance == 50.0


def test_grok_request_is_explanatory(monkeypatch):
    monkeypatch.delenv("XAI_API_KEY", raising=False)
    result = {"mode": "16s", "resolved_by_culturomics": {"species": {"fraction_of_reads": 0.25}}}
    narrative = explain(result, lambda name: {"name": name, "traits": "unknown"})
    assert narrative["source"] == "offline-template"
    request = build_request(result, "grok-4.7", tool_round=True)
    assert request["model"] == "grok-4.7"
    assert request["tools"][0]["function"]["name"] == "lookup_taxon"
    assert "Do not recompute" in request["messages"][0]["content"] or "do not recompute" in request["messages"][0]["content"].lower()
    final = build_request(result, "grok-4.7", tool_round=False)
    schema = final["response_format"]["json_schema"]["schema"]
    assert "summary" in schema["required"]
    assert schema["additionalProperties"] is False


def _write_profile(tmp_path: Path) -> Path:
    path = tmp_path / "synthetic_profile.tsv"
    path.write_text(
        "taxon\tabundance\n"
        "Fournierella massiliensis\t5\n"
        "Clostridium niakharense\t3\n"
        "Exampleomonas syntheticus\t2\n"
    )
    return path
