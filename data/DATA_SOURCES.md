# How the culturomics reference was built

Retrieved 2026-12-06. Rebuild with:

```bash
python scripts/refresh_culturomics.py --seed /path/to/culturomics_IHU_especes.xlsx
```

The seed workbook is not in git. It is a curator export (20 October 2026) from an internal strain catalogue. These columns were treated as internal and were not written to the published tables: `identifiant` (composite catalogue key), `categorie_METAGX`, `preuves_IHU`, `doublon`, and the raw `souche_type_METAGX` string. A nucleotide accession or assembly accession embedded in those fields was used only as a hint and was kept only after NCBI confirmed it.

## Inclusion

The seed sheet `Especes_IHU` has 568 rows with category Culturomics: 142 marked validly published, 267 published but not validated, and 159 proposed names whose LPSN status was blank. Diagnostics rows and 11 ambiguous rows were left out, following the curator's own rule. The curator statuses are stored as `curator_validation_status` with provenance `curator_seed_list_2026-10-20`. They were not re-downloaded from LPSN in bulk. LPSN forbids automated HTML harvesting; bulk refresh belongs on the LPSN API (`LPSN_API_TOKEN`), which was not set for this build. `validation_status` is filled when a page or paper was read for that record, or when the name was parsed from an open Europe PMC full text of an IJSEM Validation List or Notification List. See below. The October 2026 curator status is kept in `curator_validation_status` either way.

Four species were absent from the seed and were added after reading the papers and NCBI:

- *Neobacillus camarae* (Sarr et al., Antonie van Leeuwenhoek 2026; DOI 10.1007/s10482-026-02359-x). LPSN records valid publication on Validation List no. 232 (30 November 2026, DOI 10.1099/ijsem.0.007303). NCBI Taxonomy still showed the authority in quotation marks on the retrieval date.
- *Pseudomonas senegalensis* and *Pseudomonas millioni* (Sarr et al., New Microbes and New Infections 2026; DOI 10.1016/j.nmni.2026.101846; PMID 42763534; PMC13589064). LPSN: not validly published. NCBI has not created species-rank taxa; the assemblies are `Pseudomonas sp. Marseille-QA0332` (GCF_054950175.1, WGS JBUCKV000000000) and `Pseudomonas sp. Marseille-QA0892` (GCF_054950135.1, WGS JBUCKW000000000).
- *Clostridium niakharense* is a preprint only (Research Square, posted 2026-10-18, DOI 10.21203/rs.3.rs-11088235/v1). No peer-reviewed version was in PubMed or LPSN on the retrieval date. Status: `preprint (not yet effectively published)`. NCBI organism: `Clostridium sp. Marseille-QA1073` (taxid 3477507, GCF_054863625.1, WGS JBSVQM000000000).

*Sporosarcina massiliensis* was requested and not added. LPSN returns 404, NCBI has no organism record, and Europe PMC has no exact-phrase hit.

The 2016 Nature Microbiology culturomics paper (DOI 10.1038/nmicrobiol.2016.203) was retracted on 22 November 2024 (DOI 10.1038/s41564-024-01894-5). This library is not copied from that supplementary table.

## What NCBI supplied

For each name, NCBI Taxonomy was fetched by the hinted taxid or by scientific name. The taxid was kept only when the scientific name or a recorded synonym matched. Type-strain strings come from NCBI type material, or from the LPSN page when that page was read and NCBI had none. Assemblies were kept only when the NCBI organism, taxid, or type-strain token matched. Genome length, GC, contig counts, N50, CheckM v1.2.4 completeness and contamination, and the ANI taxonomy check come from NCBI Datasets v2. RefSeq exclusion and anomaly lists come from assembly esummary. 16S accessions were kept only when the nucleotide record was 400–3000 bp, mentioned 16S rRNA, and matched the taxon or strain. Annotated RNA files were used for presence and length inside the assembly. CheckM2 was not run.

NCBI's ANI check often reports a nearest-neighbor mismatch for a genuine type strain of a new species and marks that mismatch expected. Those rows are not flagged poor. `taxonomy_check_status = Inconclusive` is stored and is not itself a poor-quality flag.

## Baseline used for "resolved by culturomics"

`baseline/minimal_16s.fasta`, version `grokbiome-minimal-2026-12-06`, holds 17 public RefSeq 16S sequences listed in `baseline/SOURCES.tsv`. It is not SILVA and not GTDB. *Prevotella copri* was requested for that set and dropped because no RefSeq 16S title passed the organism-and-length filter. The *Bifidobacterium longum* record returned by the filter is subsp. *suillum* NR_145535, not the human type strain. Pass `--baseline` with SILVA or GTDB SSU for a real estimate. The percentage moves when the baseline changes.

## IJSEM Validation Lists and Notification Lists

`scripts/fetch_ijsem_validation_lists.py` rebuilds `data/validation_lists/ijsem_lists_manifest.tsv` and `ijsem_validation_index.tsv`. Discovery uses the Europe PMC REST API and the Crossref API for IJSEM (ISSN 1466-5026 and 1466-5034) from 2009 through 2026. Full text is taken only from Europe PMC JATS. `www.microbiologyresearch.org` answered this client with HTTP 403 and a Cloudflare challenge, and `robots.txt` disallows `/deliver/`. Those lists are `blocked_no_fulltext`. Names were not guessed.

On 2026-12-06 the manifest has 335 lists (113 validation, 219 notification, 3 corrigenda): 47 parsed, 282 blocked, 6 with a PMCID whose full text XML was not usable. Parsed validation lists are numbers 216–227 and 229–232. Lists 215 and 228 were found and are blocked. Older list numbers are often absent from the Crossref title; the DOI and date are still in the manifest, and the number was not invented. The index has 4,513 name rows after dropping duplicate DOI/name/act rows.

`--cross-check` matches each of the 572 library names, synonyms, and basonyms, and compares type-strain tokens (CSUR, Marseille-P/Q/QA, DSM, CECT, and the other collection prefixes in the script). A confirmation requires the binomial. A shared strain token under a different binomial is recorded and does not change the status. Sixty-two names were confirmed from the parsed lists (58 with a shared type-strain token, 4 from a notification list that does not print the type strain). Twelve October-seed rows that were "effectively published, not validly published" are now `validly published` from those lists. Ninety-six seed rows marked validly published were not in the parsed full texts, so they stay unconfirmed.

## Licenses

A license for this repository has not been chosen yet. NCBI taxonomy and assembly records are US government work. LPSN excerpts used for the spotlight species are CC BY-SA 4.0; cite Freese et al., Nucleic Acids Research 2026, DOI 10.1093/nar/gkaf1110, and link each LPSN page stored on the record. Access date: 2026-12-06. The trait file quotes only sentences taken from the papers cited on each row.
