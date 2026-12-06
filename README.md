# grokbiome

**Status: v0.0 (early release).** This is version 0.0, an early working release. Many improvements are expected: data curation of the unresolved species, the culturomics criterion, more centres, and annotation features.

grokbiome reads a microbiome profile and reports two different things. One is the share of abundance whose names are species described by the culturomics program at IHU Méditerranée Infection. The other is the share of sequences that stay unassigned on a baseline reference and become assigned once the culturomics 16S genes or genomes are added. Those fractions are computed in Python. An optional call to the xAI Grok API writes a narrative around the numbers and does not calculate them.

Suggested repository name: **grokbiome**.

This is not a clinical tool. Do not use it to diagnose or treat anyone.

Licensed under [CC BY-NC-ND 4.0](https://creativecommons.org/licenses/by-nc-nd/4.0/). See [License](#license).

Maintained by Matthieu Million, IHU Méditerranée Infection.

## Why

Most reference databases still miss part of the human microbiota that has been isolated and named by culturomics. A profile can therefore look "unknown" for organisms that already have a type strain, a 16S gene, and sometimes a genome. grokbiome keeps a sourced list of those taxa and measures how much of a sample they explain, on Illumina or Nanopore 16S data and on Illumina or Nanopore shotgun data, including MAGs.

## Author

Matthieu Million

[Grokipedia](https://grokipedia.com/page/Matthieu_Million) · [ORCID](https://orcid.org/0000-0002-5556-6947) · [Google Scholar](https://scholar.google.com/citations?user=f29ZapAAAAAJ) · [ResearchGate](https://www.researchgate.net/profile/Matthieu-Million-2)

## About the author

Matthieu Million, MD, PhD, is PU-PH in infectious diseases at IHU Méditerranée Infection (Aix-Marseille Université, Marseille, France). His work includes the culturomics description of human-associated bacteria. The genus *Millionella* was named for him. LPSN gives the etymology as: *Mil.lio.nel'la.* N.L. fem. dim. n. *Millionella*, in honor of French microbiologist Matthieu Million, who was the pioneer (2010) of the culturomics revolution (Mailhe et al., New Microbes and New Infections 2017;17:11–12, DOI [10.1016/j.nmni.2016.11.016](https://doi.org/10.1016/j.nmni.2016.11.016)). *Pseudomonas millioni* (Sarr et al. 2026, DOI [10.1016/j.nmni.2026.101846](https://doi.org/10.1016/j.nmni.2026.101846)) is likewise named in his honor, for work on the human microbiota and malnutrition. He wrote the *Fournierella* chapter of Bergey's Manual. The current name of that organism in this library is *Allofournierella massiliensis*; *Fournierella massiliensis* is retained as the basonym and is an illegitimate but validly published name (LPSN).

## Install

```bash
pip install -e ".[dev]"
```

Python 3.11 or newer. The core package has no runtime dependencies. `.[demo]` adds Streamlit.

```bash
grokbiome --help
microbiome-annotate annotate profile.tsv --out report.md --offline
```

Set `XAI_API_KEY` to ask Grok for the narrative. The model defaults to `grok-4.7` (xAI's current flagship on the OpenAI-compatible API at `https://api.x.ai/v1`). Override it with `--model` or `GROKBIOME_MODEL`. `grok-4.6` and `grok-4.5` are other text models on the same endpoint. Without a key, or with `--offline` / `GROKBIOME_OFFLINE=1`, the narrative is a local template and no request is sent. Responses are cached under `~/.cache/grokbiome`.

## Quickstart

`data/examples/synthetic_profile.tsv` is a fake abundance table, labeled synthetic. It mixes common gut species, culturomics names, the basonym *Fournierella massiliensis*, a 2026 preprint name, and a made-up genus.

```bash
grokbiome annotate data/examples/synthetic_profile.tsv --out report.md --offline
```

The offline run on that file reports **27.14%** of the abundance in culturomics taxa (4 of 7 names). *Fournierella massiliensis* is rewritten to *Allofournierella massiliensis*. *Clostridium niakharense* is shown as `preprint (not yet effectively published)`. *Exampleomonas syntheticus* is unknown. Gram stain, oxygen, and habitat are filled only where a paper was read; everything else stays `unknown`.

```text
| Input | Normalized | Abundance | Culturomics | Validation | Gram | Oxygen | Habitat |
| Faecalibacterium prausnitzii | Faecalibacterium prausnitzii | 40.0 | no | unknown | unknown | unknown | unknown |
| Escherichia coli | Escherichia coli | 10.0 | no | unknown | unknown | unknown | unknown |
| Millionella massiliensis | Millionella massiliensis | 8.0 | yes | effectively published, not validly published | unknown | unknown | unknown |
| Fournierella massiliensis | Allofournierella massiliensis | 5.0 | yes | validly published | unknown | unknown | unknown |
| Neobacillus camarae | Neobacillus camarae | 4.0 | yes | validly published | positive | facultative anaerobe | breast milk |
| Clostridium niakharense | Clostridium niakharense | 2.0 | yes | preprint (not yet effectively published) | positive | anaerobe | breast milk |
| Exampleomonas syntheticus | Exampleomonas syntheticus | 1.0 | no | unknown | unknown | unknown | unknown |
```

The same command also writes `report.json` and `report.csv`.

## Numbering

Two identifiers are kept side by side. `id_all` numbers every novel species of a centre by the ENA `first_public` date of the type-strain 16S record (NCBI CreateDate only when ENA has no date). `id_culturomics` numbers only the species placed in the culturomics series. Undated species have a blank identifier.

For IHUMI, `id_all` starts at **IHUMI-0001 *Afipia massiliensis*** (AY029562, first public 2002-05-03). The culturomics series starts at **IHUMI-C-0001 *Oceanobacillus massiliensis*** (HQ586877, first public 2011-12-02). That deposit is the one Matthieu Million identifies as the first IHUMI culturomics species. Species deposited earlier keep an `id_all` and have no `id_culturomics` number. The same pattern is used for the other centres (`CLAVEL-0001`, `CLAVEL-C-0001`, and so on). The full table is `data/teams/culturomics_species_by_team.tsv`. How each flag was assigned is in `data/teams/culturomics_flag_methods.md`.

The culturomics criterion used for those flags is provisional. Matthieu's definition, not yet applied as a re-label of the table, is: culturomics means culturing everything from a sample, as opposed to diagnostic culture.

![Cumulative novel species by centre](data/teams/team_chronology.png)

## Data sources

- Type-strain 16S dates are ENA `first_public` dates. NCBI `CreateDate` is used only when ENA has no date for that accession. RefSeq `NR_` processing dates are not used as deposit dates.
- Species descriptions are journal articles (DOI and PMID), including New Species Announcements and full descriptions, plus parsed IJSEM validation and notification lists in `data/validation_lists/`.
- The CSUR catalogue, Collection de Souches de l'Unité des Rickettsies, is [https://csur.ihu-medinfection.com/](https://csur.ihu-medinfection.com/). The public product list (3,481 strain pages) was downloaded on 6 December 2026 and used for the unresolved IHUMI names.
- NCBI Taxonomy, GenBank, and assembly records supply taxids, genomes, and some 16S accessions.
- LPSN was not bulk-downloaded. A name is marked validly published here when it is on a parsed IJSEM list or when a specific page was read. Most seed rows still carry the curator's earlier LPSN category.

## Data status and limitations

Verification counts on 6 December 2026, from `data/teams/VERIFICATION_REPORT.md`:

| Team | Verified | Corrected | Unresolved |
| --- | ---: | ---: | ---: |
| IHUMI | 391 | 3 | 178 |
| Clavel | 123 | 1 | 0 |
| Liu | 156 | 5 | 0 |
| Lawley | 34 | 0 | 0 |
| Bae | 6 | 1 | 0 |
| KRIBB | 7 | 1 | 0 |
| BGI | 3 | 1 | 0 |
| Seoul | 0 | 1 | 0 |
| Wang, Sommer, Honda, Fischbach, Poyet | no species rows | | |

178 IHUMI rows are still unresolved. 166 of them have no verified 16S date. 173 unresolved names are absent from the CSUR catalogue that was downloaded.

Eleven IHUMI rows cite a description paper from another team. The team assignment was not changed: *Noviherbaspirillum massiliense*, *Alistipes communis*, *Virgibacillus salexigens*, *Merdimmobilis hominis*, *Megamonas funiformis*, *Amedibacterium intestinale*, *Candidatus Centipeda massiliensis*, *Microbacterium tenebrionis*, *Blautia caccae*, *Clostridium intestinale*, and *Salimicrobium halophilum*.

*Anaerolactibacter massiliensis* has an open accession conflict: the table has LT960585 and one article quotes JX101683. The species is not in the CSUR catalogue. The table was left as LT960585.

Clavel, Lawley, and Liu include species verified from a multi-species collection paper rather than a one-species protologue. The row note says so.

## How Grok is used

Grok sees the JSON that the deterministic code already produced. The system prompt tells it not to recompute percentages and to say unknown when a fact is missing. On the first round the API is given one tool, `lookup_taxon`, which reads only the local library and trait table. The final turn asks for a JSON object (`summary`, `culturomics_interpretation`, `unknowns`, `clinical_disclaimer`) through `response_format` JSON schema. If the model names a trait the tool did not return, the prompt requires the word unknown. The numeric blocks in the markdown report are copied from the Python result, not parsed back out of the narrative.

## Resolved by culturomics

A name match is not the same thing as a sequence that the baseline could not place. For sequences, grokbiome classifies twice: baseline only, then baseline plus the culturomics reference. A read or ASV counts as resolved when the first pass has no species call (unassigned, genus-only, or an ambiguous tie) and the second pass assigns a culturomics species. The same comparison is reported at genus rank. Both a read-weighted percentage and an unweighted percentage of sequences or ASVs are reported, with the species that account for the gain.

The bundled baseline is `grokbiome-minimal-2026-12-06` (17 RefSeq 16S genes; see `src/grokbiome/data/baseline/SOURCES.tsv`). It is a demonstration set. A real percentage needs the baseline you actually use, passed with `--baseline`, and the README of that database for its version. SILVA and GTDB are not redistributed here.

Species identity for 16S follows Kim et al., Int J Syst Evol Microbiol 2014;64:346–351 (DOI 10.1099/ijs.0.059774-0): 98.65% over the aligned overlap. The genus screen defaults to 94.5%. Two species calls within 0.5 percentage points are a tie: no species is called, and the genus is kept when the tied references share one. Identity is a semi-global alignment (free ends on the reference), so a short amplicon is scored on the region it covers rather than against the unsequenced parts of the gene.

### Illumina 16S

```bash
grokbiome resolve-16s asvs.fasta --asv-table asv_table.tsv --platform illumina --out resolve.md --offline
```

Accept a denoised ASV FASTA plus a DADA2 or QIIME 2 count table (TSV). Raw paired FASTQ is not required. If you want to denoise first, run DADA2 or QIIME 2 yourself and pass the outputs; those tools are not installed by this package and are not used in CI. Reads shorter than about 900 bp are treated as Illumina when `--platform` is omitted. The region label is a length heuristic (`likely-V4`, `likely-V3-V4`, `near-full-length`), not a primer match. Minimum aligned length is 200 bp. Because V4 is short, 98.65% is a weak species boundary: ties are flagged and the call falls back to genus.

### Nanopore 16S

Near-full-length reads can be FASTA or FASTQ. If `minimap2` is on `PATH` it is used for shotgun placement; the 16S path in this release uses the pure-Python aligner so CI does not need minimap2. Chemistry defaults:

| Chemistry | Species identity | Genus identity | Minimum aligned bp | Placement |
| --- | ---: | ---: | ---: | --- |
| Illumina | 98.65% | 94.5% | 200 | best hit |
| Nanopore R10.4.1 | 97% | 94.5% | 800 | 8-iteration EM, weight = abundance × identity^8 |
| Nanopore R9.4.1 | 95% | 92% | 700 | same EM |

Auto-detection uses R9.4.1 only when the median length is at least 900 and the mean Phred score is below 12. Otherwise long reads default to R10.4.1. Set `--chemistry` explicitly when you know the flow cell. Every call also records whether it would pass a strict 98.65% identity. The looser operating points exist because read error, not biology, moves the observed identity.

### Shotgun

```bash
grokbiome resolve-shotgun --reads reads.fasta --platform nanopore \
  --baseline-genomes baseline_genomes/ --culturomics-genomes culturomics_genomes/ \
  --out shotgun.md --offline
```

Culturomics genomes are not in the git tree. `scripts/fetch_genomes.py` downloads them from the NCBI ftp paths stored on each record into a directory you choose. Build a baseline the same way from RefSeq or GTDB representatives, or point the tool at genomes you already have. With `minimap2` installed, Illumina uses `-x sr` and Nanopore uses `-x map-ont`. Hits are kept when identity, aligned length, and MAPQ (when the aligner reports it) pass the chemistry table. The species screen is about 95% ANI for genomes; the read-level fallback uses the chemistry identity (95% Illumina, 94% R10.4.1, 90% R9.4.1). Abundance is reported as a share of reads and again after dividing by genome length. Resolved reads are those with no baseline species placement that land on a culturomics genome, weighted by reads and by aligned bases.

You can also pass two read-level assignment tables (`--assignments-baseline` and `--assignments-combined`) from Kraken 2, Bracken, sylph, or sourmash after you have turned them into `id`, `species`, `source`, and `bases`. The counterfactual needs both tables. A single combined profile cannot say what the baseline would have missed.

CI does not run minimap2 or download genomes. Tests use tiny synthetic genomes and the pure-Python aligner.

### MAGs

```bash
grokbiome resolve-mags mags/ --baseline-genomes baseline_genomes/ \
  --culturomics-genomes culturomics_genomes/ --checkm quality.tsv \
  --abundance coverm.tsv --out mags.md --offline
```

Each bin is compared with skani or fastANI when one of those is installed, otherwise with a Mash-style k-mer estimate (Jaccard converted to ANI, and query k-mer containment as the aligned-fraction proxy). A species call needs ANI ≥ 95% and aligned fraction ≥ 50% (both flags, in line with GTDB and the MIMAG species boundary). A MAG is resolved by culturomics when the baseline has no species hit and the culturomics set does. The report gives the percentage of bins, the same percentage inside MIMAG high quality (≥90% complete and <5% contaminated) and medium quality (≥50% complete and <10% contaminated), an abundance-weighted percentage when a table is provided, and a per-MAG row with the hit, ANI, aligned fraction, accession, and status `resolved_by_culturomics`, `already_known`, or `still_unknown`.

The k-mer fallback sketches deterministically and is only there so tests can run. Use skani or fastANI on real bins.

## Culturomics reference

572 species are in `src/grokbiome/data/culturomics/species.jsonl`. 568 come from the curator seed of 20 October 2026. Four were added from 2024–2026 literature and were not in that seed: *Neobacillus camarae*, *Pseudomonas senegalensis*, *Pseudomonas millioni*, and *Clostridium niakharense*. Coverage on 2026-12-06:

| | Count |
| --- | ---: |
| Species | 572 |
| NCBI taxid | 419 |
| Standalone 16S accession, with sequence bundled | 404 |
| 16S found in the assembly or as an accession | 418 |
| Genome assembly | 384 |
| Genome length | 380 |
| GC% | 376 |
| Validation status re-read from LPSN or the paper | 6 |
| Of which validly published | 2 |
| Preprint, not effectively published | 1 |
| Curator LPSN category, not re-fetched | 568 |
| Poor-quality assemblies | 103 |
| No public genome | 188 |

Synonyms and basonyms are on every record that has them (`synonyms`, `basonym`). Either name resolves to the same entry. Missing accessions, DOIs, and validation-list numbers are JSON null.

`grokbiome culturomics-qc` reprints the QC tables. Thresholds default to completeness < 90%, contamination > 5%, more than 500 contigs, N50 < 10 kb, RefSeq exclusion, an NCBI anomaly, no 16S at least 1000 bp, or a real taxonomy mismatch. Among the 103 flagged assemblies the reasons were: contamination 53, completeness 50, excluded from RefSeq 29, NCBI anomaly 7, 16S shorter than 1000 bp 4, contig count 4, N50 1. A genome can carry more than one reason. The full rows are in `src/grokbiome/data/qc/poor_quality_genomes.tsv` and `culturomics_genome_qc.tsv`. Species with no assembly are listed in `no_public_genome.tsv`.

Details of the search, including papers that were seen and not added, are in `data/DATA_SOURCES.md`.

## Python API

```python
from grokbiome import annotate_profile, load_library, resolve_16s
from grokbiome.parsers import read_profile
from grokbiome.traits import load_traits

result = annotate_profile(read_profile("profile.tsv"), load_library(), load_traits(), offline=True)
print(result["culturomics_abundance"]["fraction_of_abundance"])
```

`resolve_16s`, `resolve_shotgun`, and `resolve_mags` return the same kind of dictionary the CLI writes.

## License

This project is licensed under [CC BY-NC-ND 4.0](https://creativecommons.org/licenses/by-nc-nd/4.0/) (Creative Commons Attribution-NonCommercial-NoDerivatives 4.0 International). Share and cite, no modification, no commercial use; for other uses contact the author. The full legal text is in [LICENSE](LICENSE).

Underlying public data (GenBank/ENA, publications, IJSEM lists) stay under their own terms. NCBI sequence data are US government works, and the few fields copied from an individual LPSN page are CC BY-SA 4.0 (cite Freese et al., Nucleic Acids Research 2026, DOI 10.1093/nar/gkaf1110). Trait sentences are quoted from the papers named in `traits.jsonl`.

To cite the software, use `CITATION.cff`. The author is Matthieu Million, IHU Méditerranée Infection.

## Limitations

- The curator validation categories for the 568 seed species were not re-downloaded from LPSN. IJSEM validation-list numbers for those rows are null.
- NCBI and the protologue sometimes disagree by a small amount on length or GC (for example *P. millioni* 4,657,995 bp at NCBI versus 4,658,126 bp in the paper; *N. camarae* GC 42.5% versus 42.3%). Both values are stored, with provenance. Nothing was averaged.
- Standalone 16S accessions were not found for several new species, including the 2026 additions. Their 16S lengths come from the annotated genome RNA file.
- *N. camarae* is validly published on LPSN Validation List 232, while the NCBI authority was still quoted on the retrieval date.
- The bundled 16S baseline is small and includes *Bifidobacterium longum* subsp. *suillum* rather than the human type strain. Resolved-by-culturomics percentages from that baseline are illustrations.
- Short Illumina amplicons and noisy Nanopore reads will not reproduce a full-length 98.65% species call. Nanopore operating thresholds are deliberately looser and are labeled as such.
- Pure-Python alignment and the Mash-style MAG estimate are for tests and small examples. Real shotgun and MAG runs should use minimap2 and skani or fastANI.
- CheckM2 was not run. Completeness and contamination are NCBI CheckM v1.2.4 when Datasets provided them, otherwise null.
- Grok can still phrase a sentence badly. It is not allowed to be the source of the percentages, and the report keeps those percentages in their own section.

## Disclaimer

grokbiome is a research annotation aid. It is not for clinical decision-making. A culturomics name, a pathogenicity field, or a narrative is not a diagnosis.
