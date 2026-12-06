# How the culturomics flag was assigned

Two identifiers are stored for every species.

`id_all` numbers every novel species of a centre by the ENA `first_public` date of the 16S record (NCBI CreateDate only if ENA had no date). Undated species keep a blank `id_all`.

`id_culturomics` numbers only species isolated through culturomics or a large-scale culture collection. Classical one-off anaerobic descriptions are `no` and have a blank `id_culturomics`. Cases that could not be decided from the paper that named the species are `ambiguous`, not deleted.

## IHUMI

The species list is the curated library. Culturomics is taken to start at the first public date of *Oceanobacillus massiliensis* `HQ586877` (2011-12-02), the deposit Matthieu Million identifies as the first culturomics species. A dated library species on or after that day is `yes`. A dated species before that day is `no`. A library species with no verified 16S date is `ambiguous`, because it cannot be placed relative to the cutoff.

## Clavel (RWTH Aachen)

`yes` when the name was taken from a large-scale collection or a high-throughput description paper:

- HiBC, Hitch et al. 2025, DOI 10.1038/s41467-025-59229-9
- Pig intestine collection, Wylensek et al. 2020, DOI 10.1038/s41467-020-19929-w
- High-throughput genomic description, Hitch et al. 2021, DOI 10.1038/s43705-021-00017-z (Lawley is a coauthor; the same species are also numbered under Lawley)

`no` for the earlier single-species mouse or human protologues (2007–2019), including *Clostridium saccharogumia*, *Enterorhabdus*, *Bacteroides sartorii*, *Acetatifactor muris*, *Intestinimonas butyriciproducens*, *Parvibacter caecicola*, *Streptococcus danieliae*, *Murimonas intestini*, and *Sporofaciens musculi*.

`ambiguous` for the chicken synthetic-community paper (DOI 10.1128/msystems.01300-20) and the 2024 nomenclatural-harmonisation paper (DOI 10.1016/j.syapm.2024.126543). Those texts name species, but they are not themselves a culturomics screen.

miBC (Lagkouvardos et al. 2016, DOI 10.1038/nmicrobiol.2016.131) is the mouse collection, but its open full text did not yield `sp. nov.` names, so no miBC-only species were numbered.

## Lawley / Forster (Sanger)

`yes` only for species named in Hitch, Riedel, Oren, Overmann, Lawley and Clavel 2021 (DOI 10.1038/s43705-021-00017-z). Browne et al. 2016 and Forster et al. 2019 describe the culture collections but did not list new `sp. nov.` names in the open full text. That gap is incomplete coverage, not a count of zero isolates.

## Liu (hGMB)

`yes` for names in the cultured-biobank papers:

- Liu et al. 2021, DOI 10.1186/s40168-021-01064-3
- the rheumatoid-arthritis gut biobank, DOI 10.1002/imt2.242
- the multi-species protologues by the same authors, DOI 10.1099/ijsem.0.005276 and DOI 10.1099/ijsem.0.005648

`ambiguous` for the metabolite-profiling paper (DOI 10.1002/imt2.58), the Christensenella resource paper (DOI 10.1080/19490976.2024.2347725), and the single-species *Pararoseburia lenta* protologue (DOI 10.1099/ijsem.0.005371).

## BGI-Shenzhen

The four recovered names come from single-taxon protologues. Zou et al. 2019 and Lin et al. 2023 (DOI 10.1038/s41467-023-37396-x) are the CGR catalogues, and those open texts did not list these `sp. nov.` names. The four species are `ambiguous`, not dropped and not given a `BGI-C` number.

## Seoul (Huh, Park, Yeo)

*Selenobaculum gbiensis* (Yeo et al. 2023, DOI 10.1038/s41598-023-42017-0) is one new gut species. Park, Yeo, Ryu and Huh 2024 (DOI 10.1038/s41598-024-71370-x) is the culturomics case study and does not name it. The species is `ambiguous`. *Chryseobacterium vaccae* and *Lelliottia jeotgali* are not human-gut isolations and are not in this species table.

## Bae (Kyung Hee) and KRIBB/KCTC

Every retrieved name is a single-species “isolated from human faeces” protologue. Those are classical descriptions, so `culturomics_flag` is `no`. They keep an `id_all`.

## Wang, Sommer, Honda, Fischbach, Poyet

Author searches of the open literature returned no `sp. nov.` names. Both counts are zero. Supplementary tables that are not in Europe PMC full text were not parsed, so a later named species could still exist.
