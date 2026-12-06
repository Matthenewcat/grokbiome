from grokbiome.align import sequence_identity
from grokbiome.classify16s import (
    Reference16S,
    assign_within_top_window,
    classify_sequences,
    detect_platform,
    em_assign_identities,
)
from grokbiome.mags import GenomeSketch, MagRecord, resolve_mags
from grokbiome.parsers import SequenceRecord
from grokbiome.resolve16s import resolve_16s
from grokbiome.shotgun import GenomeRef, resolve_shotgun
from grokbiome.thresholds import ILLUMINA, NANOPORE_R10

BASE = ("ACGTACGTACGTACGT" * 8 + "AAAAACCCCCGGGGGTTTTT") * 8
CULT = ("TGCATGCATGCATGCA" * 8 + "CCCCCGGGGGTTTTTAAAAA") * 8
CULT_B = ("TGCATGCATGCATGCA" * 8 + "GGGGGTTTTTAAAAACCCCC") * 8


def test_identity_exact_substring_and_mismatch():
    assert sequence_identity(BASE[10:40], BASE)[0] == 1
    query = BASE[:40]
    mutated = "T" + query[1:]
    identity, matches, aligned = sequence_identity(mutated, BASE)
    assert matches == aligned - 1
    assert identity == matches / aligned


def test_illumina_resolved_and_ambiguous():
    baseline = [Reference16S.build("base", BASE, "Escherichia coli", "baseline", "BASE")]
    cult = [
        Reference16S.build("cult", CULT, "Millionella massiliensis", "culturomics", "CULT"),
        Reference16S.build("cultb", CULT_B, "Millionella alia", "culturomics", "CULTB"),
    ]
    records = [
        SequenceRecord("known", BASE[20:250], 10),
        SequenceRecord("gained", CULT[20:250], 5),
        SequenceRecord("noise", "ATATATATATATATATATATATATATATATATATATATAT", 1),
    ]
    result = resolve_16s(
        records,
        baseline,
        cult,
        platform="illumina",
        chemistry="illumina",
        baseline_name="synthetic-baseline",
        baseline_version="test",
    )
    assert result["region"] == "likely-V4"
    gained = {row["id"]: row for row in result["sequences"]}
    assert gained["known"]["resolved_by_culturomics_species"] is False
    assert gained["known"]["combined_species"] == "Escherichia coli"
    assert gained["gained"]["resolved_by_culturomics_species"] is True
    assert result["resolved_by_culturomics"]["species"]["fraction_of_reads"] == 5 / 16
    assert result["resolved_by_culturomics"]["species"]["by_taxon"][0]["name"] == "Millionella massiliensis"
    # Identical sequences in two species are an ambiguous tie, not a species call.
    tie = classify_sequences(
        [CULT],
        [
            Reference16S.build("a", CULT, "Genus one", "culturomics"),
            Reference16S.build("b", CULT, "Genus two", "culturomics"),
        ],
        ILLUMINA,
    )[0]
    assert tie.ambiguous is True
    assert tie.species is None


def test_nanopore_platform_and_noisy_read():
    platform, chemistry, _note = detect_platform([1400, 1500, 1450], mean_phred=18)
    assert platform == "nanopore" and chemistry == "r10.4.1"
    platform, chemistry, _note = detect_platform([1400], mean_phred=9)
    assert chemistry == "r9.4.1"
    read = "".join(base if index % 40 else ("C" if base != "C" else "G") for index, base in enumerate(CULT))
    placement = classify_sequences(
        [read],
        [Reference16S.build("cult", CULT, "Clostridium niakharense", "culturomics")],
        NANOPORE_R10,
    )[0]
    assert placement.species == "Clostridium niakharense"
    assert placement.identity is not None and placement.identity < 0.9865
    assert placement.passes_strict_9865 is False


def test_shotgun_length_normalization_and_resolved_reads():
    baseline = [GenomeRef("eco", BASE * 2, "Escherichia coli", "baseline", len(BASE) * 2, frozenset())]
    # Rebuild kmers via the loader path by constructing properly.
    from grokbiome.align import kmers_of

    baseline = [
        GenomeRef("eco", BASE * 2, "Escherichia coli", "baseline", len(BASE) * 2, frozenset(kmers_of(BASE * 2)))
    ]
    cult_seq = CULT * 2
    cult = [GenomeRef("mil", cult_seq, "Millionella massiliensis", "culturomics", len(cult_seq), frozenset(kmers_of(cult_seq)))]
    reads = [
        SequenceRecord("r1", BASE[:80], 2),
        SequenceRecord("r2", CULT[:80], 2),
    ]
    result = resolve_shotgun(reads, baseline, cult, platform="illumina", chemistry="illumina", mapper="python")
    assert result["resolved_by_culturomics"]["fraction_of_reads"] == 0.5
    assert result["resolved_by_culturomics"]["by_species"][0]["species"] == "Millionella massiliensis"
    shares = {row["species"]: row["length_normalized_relative_abundance"] for row in result["abundance"]}
    assert abs(shares["Escherichia coli"] - 0.5) < 1e-6
    assert abs(shares["Millionella massiliensis"] - 0.5) < 1e-6


def test_mags_resolved_stratified_by_quality():
    baseline = [GenomeSketch("eco", "Escherichia coli", "baseline", "GCF_BASE", BASE * 3)]
    cult = [GenomeSketch("mil", "Millionella massiliensis", "culturomics", "GCF_MIL", CULT * 3)]
    mags = [
        MagRecord("bin_known", BASE * 3, 95, 1, 10),
        MagRecord("bin_new", CULT * 3, 92, 2, 30),
        MagRecord("bin_unknown", "NNNNACGT" * 20, 40, 20, 5),
    ]
    result = resolve_mags(mags, baseline, cult)
    by_id = {row["mag_id"]: row for row in result["mags"]}
    assert by_id["bin_known"]["status"] == "already_known"
    assert by_id["bin_new"]["status"] == "resolved_by_culturomics"
    assert by_id["bin_new"]["quality"] == "high"
    assert by_id["bin_unknown"]["status"] == "still_unknown"
    assert result["fraction_resolved"] == 1 / 3
    assert result["by_mimag_quality"]["high"]["fraction_resolved"] == 0.5
    weighted = result["fraction_resolved_abundance_weighted"]
    assert weighted == 30 / 45


def test_error_tolerant_window_and_em():
    unique = assign_within_top_window(
        [(0.93, 1200, "Millionella massiliensis", "culturomics"), (0.90, 1200, "Escherichia coli", "baseline")],
        species_floor=0.90,
        genus_floor=0.85,
        min_aligned_bp=800,
        window=0.01,
    )
    assert unique["species"] == "Millionella massiliensis"
    tie = assign_within_top_window(
        [(0.93, 1200, "Millionella massiliensis", "culturomics"), (0.925, 1200, "Escherichia coli", "baseline")],
        species_floor=0.90,
        genus_floor=0.85,
        min_aligned_bp=800,
        window=0.01,
    )
    assert tie["ambiguous"] is True and tie["species"] is None
    below = assign_within_top_window(
        [(0.88, 1200, "Millionella massiliensis", "culturomics")],
        species_floor=0.90,
        genus_floor=0.85,
        min_aligned_bp=800,
    )
    assert below["species"] is None and below["genus"] == "Millionella"
    reads = [
        [("cult", 0.94, 1000, "Millionella massiliensis", "culturomics")],
        [("cult", 0.93, 1000, "Millionella massiliensis", "culturomics")],
        [("eco", 0.93, 1000, "Escherichia coli", "baseline")],
    ]
    calls, soft = em_assign_identities(
        reads, species_floor=0.90, genus_floor=0.85, min_aligned_bp=800, iterations=4
    )
    assert [call["species"] for call in calls] == [
        "Millionella massiliensis",
        "Millionella massiliensis",
        "Escherichia coli",
    ]
    assert sum(mass.get("Millionella massiliensis", 0) for mass in soft) == 2
