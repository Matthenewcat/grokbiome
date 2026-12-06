from grokbiome.names import binomial, name_keys, normalize_name
from grokbiome.qc import QcThresholds, poor_quality_reasons


def test_metaphlan_and_synonym_keys():
    assert binomial("s__Faecalibacterium_prausnitzii") == "Faecalibacterium prausnitzii"
    assert "fournierella massiliensis" in name_keys("Fournierella massiliensis")
    assert normalize_name("  Candidatus Blastococcus massiliensis (ex Liu et al. 2021)") == (
        "Candidatus Blastococcus massiliensis"
    )
    assert binomial("Candidatus Blastococcus massiliensis") == "Blastococcus massiliensis"


def test_qc_flags_use_only_present_values():
    reasons = poor_quality_reasons(
        {
            "checkm_completeness": 80,
            "checkm_contamination": 6,
            "n_contigs": 600,
            "contig_n50": 5000,
            "excluded_from_refseq": True,
            "anomalies": "many frameshifted proteins",
            "rrna_16s_found": False,
            "rrna_16s_length": 400,
            "taxonomy_mismatch": True,
        }
    )
    assert "completeness_below_90" in reasons
    assert "contamination_above_5" in reasons
    assert "contigs_above_500" in reasons
    assert "n50_below_10000" in reasons
    assert "excluded_from_refseq" in reasons
    assert "ncbi_anomaly" in reasons
    assert "no_16s_found" in reasons
    assert "rrna_16s_shorter_than_1000" in reasons
    assert "taxonomy_mismatch" in reasons
    assert poor_quality_reasons({"checkm_completeness": None, "rrna_16s_found": True}) == []
    custom = poor_quality_reasons({"checkm_contamination": 2}, QcThresholds(max_contamination=1))
    assert custom == ["contamination_above_1"]
