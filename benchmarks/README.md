# Real-data benchmark

Twenty public human gut runs were mapped with minimap2 2.26. Percentages below are from those alignments. They are not estimated.

The commands that produced them are `benchmarks/analyze_16s.py` and `benchmarks/analyze_shotgun.py`. FASTQs, SILVA, and genome FASTA files are downloaded into `benchmarks/cache/` and are not committed.

## Samples

`benchmarks/samples.tsv` lists the BioProject, run, platform, chemistry, ENA read and base counts, the subsample actually analysed, and the citation.

No Senegalese 16S or shotgun run with a clear stool community and a usable file size was returned by the ENA queries used here. The sets below are the public substitutes.

| Set | Study | What it is |
| --- | --- | --- |
| 5 × 16S Illumina | PRJDB14078 | MiSeq paired 16S from human stool in a BNT162b2 vaccine study. DOI [10.1038/s42003-023-04755-9](https://doi.org/10.1038/s42003-023-04755-9). The abstract does not name the primers. Reads are 301 bp, which the package length heuristic labels `likely-V4`. |
| 5 × 16S Nanopore | PRJEB47459 | GridION 16S from samples ENA titles as stool. DOI [10.1128/msystems.00750-21](https://doi.org/10.1128/msystems.00750-21). ENA protocol is `16S_pcr/adapter_ligation`. The flow cell (R9.4.1 or R10.4.1) is not stated in the abstract, so species calls use 98.65% identity and an 800 bp minimum alignment, not the package's error-tolerant Nanopore cutoffs. Median read length is about 1.4 kb (`near-full-length`). |
| 5 × shotgun Illumina | PRJNA739008 | NextSeq 500 paired WGS of stool from children with severe acute malnutrition in Madarounfa, Niger, plus the placebo arm. DOI [10.1016/S2666-5247(23)00213-6](https://doi.org/10.1016/S2666-5247(23)00213-6). |
| 5 × shotgun Nanopore | PRJNA763692 | PromethION faecal metagenomes from Inner Mongolia. DOI [10.1038/s41564-022-01270-1](https://doi.org/10.1038/s41564-022-01270-1). The abstract does not name the flow cell. |

## Subsampling

- Illumina 16S: `seqtk sample -s42` kept 50,000 read pairs. Mates were classified as separate reads (100,000 reads). Pairs were not merged.
- Nanopore 16S: every read was used. All five runs are below 50,000 reads.
- Shotgun Illumina: every read was used. Each run is already under 1.3 million pairs and under 0.4 Gbp, inside the 1–2 million read / 2 Gbp example cap. Mates were classified separately, so `reads_processed` is about twice the ENA spot count.
- Shotgun Nanopore: the FASTQ was read from the start of the ENA file until 2,000,000,000 bp. Read counts are in `benchmarks/results/summary.tsv`.

SRR16329004 was dropped. Two attempts to stream it from ENA ended with `curl: (18) transfer closed` and a truncated gzip (`pigz: corrupted -- incomplete deflate data`) at about 0.55 Gbp. SRR16329017 from the same BioProject replaced it and completed the 2 Gbp cutoff.

## Baselines

**16S.** SILVA 138.2 SSURef NR99 (`SILVA_138.2_SSURef_NR99_tax_silva.fasta.gz`, 201,107,829 bytes from `ftp.arb-silva.de`). The whole NR99 file was used, including non-bacterial SSU records. Culturomics sequences are the bundled type-strain 16S genes (`src/grokbiome/data/culturomics/type_16s.fasta`).

**Shotgun.** The sylph GTDB-R220 database is about 13 GB and sylph's own documentation asks for about 15 GB of RAM to profile it. This machine has 16 GB of RAM, so that database was not loaded. The baseline that was mapped is 17 RefSeq assemblies, one per species in `src/grokbiome/data/baseline/SOURCES.tsv`, listed in `benchmarks/baseline_genome_names.json`. The *Bifidobacterium longum* assembly NCBI returned for that table's taxid is subsp. *suillum* (GCF_017132755.1). This is not a full GTDB representative set. Reads from gut species outside these 17 can look unclassified and then match a culturomics genome, so the shotgun "resolved" percentages are higher than they would be against all of GTDB.

Culturomics genomes: 380 assemblies downloaded from the NCBI paths stored on the library (384 library genomes; 4 had no FTP path). Placed reads use minimap2 identity ≥ 95% and at least 50 bp aligned (Illumina) or 200 bp (Nanopore).

A read is resolved at species level when the baseline alignment assigns no species and the baseline-plus-culturomics alignment assigns a culturomics assembly or 16S gene. Genus resolution is the same rule one rank up. Ties within 0.5 percentage points of identity are left unassigned at species rank.

## Results

Full table: `benchmarks/results/summary.tsv`. Per-sample JSON is beside it. Memory is peak `VmHWM` of the minimap2 process.

### 16S Illumina (100,000 reads = 50,000 pairs)

| Run | Culturomics abundance | Resolved species | Resolved genus | Top resolved species | Time (s) | Peak RSS |
| --- | ---: | ---: | ---: | --- | ---: | ---: |
| DRR396878 | 0.185% | 0.019% | 0.018% | Lachnoclostridium edouardi (16) | 52.8 | 3.7 GB |
| DRR396885 | 0.428% | 0.070% | 0.070% | Alistipes senegalensis (39) | 47.4 | 3.7 GB |
| DRR396910 | 3.297% | 0.368% | 0.362% | Dialister massiliensis (222) | 51.5 | 3.7 GB |
| DRR396912 | 0.047% | 0.010% | 0.010% | Lachnoclostridium edouardi (9) | 51.0 | 3.7 GB |
| DRR396915 | 0.997% | 0.245% | 0.245% | Megasphaera massiliensis (157) | 48.6 | 3.7 GB |

### 16S Nanopore (all reads, 98.65%, ≥ 800 bp)

| Run | Reads | Culturomics abundance | Resolved species | Resolved genus | Time (s) | Peak RSS |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| ERR6688887 | 23,055 | 0% | 0% | 0% | 412.0 | 4.1 GB |
| ERR6688893 | 26,372 | 0% | 0% | 0% | 292.9 | 4.1 GB |
| ERR6688896 | 13,496 | 0% | 0% | 0% | 238.6 | 4.0 GB |
| ERR6688898 | 23,768 | 0% | 0% | 0% | 437.3 | 4.1 GB |
| ERR6688900 | 21,212 | 0% | 0% | 0% | 367.8 | 4.1 GB |

No Nanopore 16S read in these five files passed the strict full-length threshold onto a culturomics type-strain sequence that SILVA had not already assigned. That is the measured result at 98.65%, not an imputed R9/R10 operating point.

### Shotgun Illumina (all mates, 95% identity)

| Run | Reads | Culturomics abundance | Resolved species | Resolved genus | Top resolved species | Time (s) | Peak RSS |
| --- | ---: | ---: | ---: | --- | ---: | ---: | ---: |
| SRR14860069 | 1,930,218 | 0.885% | 0.751% | 0.751% | Senegalimassilia anaerobia (3,412) | 58.9 | 11.3 GB |
| SRR14860070 | 1,624,946 | 3.690% | 3.419% | 3.419% | Corynebacterium senegalense (35,781) | 50.5 | 11.2 GB |
| SRR14860071 | 2,393,010 | 0.717% | 0.541% | 0.541% | Collinsella vaginalis (1,181) | 62.9 | 11.1 GB |
| SRR14860074 | 2,046,702 | 2.881% | 2.391% | 2.391% | Streptococcus bouchesdurhonensis (14,491) | 76.9 | 11.1 GB |
| SRR14860174 | 2,581,770 | 3.854% | 3.356% | 3.356% | Prevotella merdae (32,119) | 54.5 | 11.1 GB |

### Shotgun Nanopore (2 Gbp from the start of each FASTQ, 95% identity)

| Run | Reads kept | Culturomics abundance | Resolved species | Resolved genus | Time (s) | Peak RSS |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| SRR16328990 | 777,889 | 0.024% | 0.024% | 0.024% | 269.9 | 10.6 GB |
| SRR16329001 | 558,490 | 0.039% | 0.038% | 0.038% | 350.8 | 11.6 GB |
| SRR16329002 | 458,302 | 0.049% | 0.046% | 0.046% | 381.7 | 10.7 GB |
| SRR16329006 | 648,710 | 0.037% | 0.037% | 0.037% | 321.2 | 11.7 GB |
| SRR16329017 | 818,820 | 0.036% | 0.035% | 0.035% | 324.8 | 11.3 GB |

Base-weighted resolved fractions were not computed. Each read counts once.

## MAGs

MEGAHIT 1.2.9 and MetaBAT 2.15 were run on one shotgun Illumina sample, SRR14860070 (812,473 pairs, the full ENA run). Assembly: 15,848 contigs, 19,469,828 bp, N50 1,962 bp, 268 seconds. MetaBAT2 formed 7 bins (minimum contig 1,500 bp). CheckM was not run, so MIMAG quality is unknown and the abundance-weighted MAG percentage is absent.

fastANI against the 17 RefSeq genomes and the 380 culturomics assemblies: **0 of 7 bins** met ANI ≥ 95% and aligned fraction ≥ 50% on a culturomics genome. One bin is an `already_known` hit to the baseline *Bifidobacterium longum* genome (96.10% ANI, 314/379 fragments). The other best hits are also below 95% ANI (highest otherwise 91.24% to baseline *Collinsella aerofaciens*). Details: `benchmarks/results/SRR14860070_mags_fastani.json`.

The other four Illumina shotgun runs were assembled in a later pass. See the follow-up below. Flye was installed and then tried on one 2 Gbp Nanopore file.

## Follow-up: Nanopore 16S, UHGG, and the five Illumina MAG sets

### Nanopore 16S was 0% because the reads sit near 92% identity

The five SILVA alignments were re-read, and each run was mapped again to the 404 culturomics 16S sequences alone (`minimap2 -x map-ont -N 20`) so a culturomics reference could not be dropped by `-N 3` against SILVA. Both strands are present (about half the best SILVA hits are on the reverse strand). All 404 culturomics sequences are in the combined index. Median best-hit identity at ≥800 bp is 0.917–0.919 against SILVA. Against the culturomics sequences alone it is about 0.86 (0.9005 on ERR6688893). Zero reads with an alignment of at least 800 bp reach 98.65% identity to SILVA.

ENA run ERR6688887 is titled GridION, `run_date` 2019-11-29, primers 27F/1492R (`target_subfragment` V1-9). The XML does not name the flow cell or the basecaller. R10.4.1 was not available in November 2019, so the chemistry is R9.4.1-era. The first 2,000 reads of that file have median Phred 18.9, which does not match the ~8% alignment divergence, so the quality scores were not used to name a basecaller.

`benchmarks/rerun_nanopore_16s.py` rescores the same alignments with a floor of 90% identity, an 800 bp minimum, and a 1 percentage point window around the top hit, plus an Emu-style EM (`identity**8`, 8 iterations) over the minimap2 candidates. Resolved species stays 0% for the window rule and the single best hit: when a culturomics sequence is best, SILVA has also made a species call. Best-hit culturomics abundance is 0.049–0.143% of reads. EM soft mass on a culturomics name when the SILVA window call is empty is 0.008–0.056% of reads. Table: `benchmarks/results/nanopore_16s_before_after.tsv`.

### Shotgun baseline is UHGG v2.0.2, not 17 RefSeq genomes

sylph 1.0.0 sketched the 4,744 UHGG v2.0.2 species representatives (MGnify human-gut v2.0.2) and the 380 culturomics assemblies. The database sketch is 434 MB. skani compared each culturomics assembly with those representatives: 216 of 380 have a neighbor at ≥95% ANI and ≥50% aligned fraction, 20 have a weaker hit, and 144 have no hit at aligned fraction ≥30%. A species is resolved when sylph (`profile --estimate-unknown`, default 95% adjusted ANI) detects a culturomics genome in that last group. That abundance is 0% on all 10 samples. Culturomics genomes that do have a UHGG neighbor still account for 0–1.563% of sequence abundance. The minimap2 figures against 17 RefSeq genomes are the "before" column in `benchmarks/results/shotgun_sylph_before_after.tsv`. Peak RSS of the timed Nanopore profiles was about 1.0 GB.

### Illumina MAGs against UHGG

MEGAHIT and MetaBAT2 on all five Illumina shotgun samples produced 22 bins (2, 7, 4, 4, and 5). Assembly lengths are 5.87, 19.47, 8.63, 9.39, and 18.40 Mbp. skani: 14 bins match a UHGG representative at ≥95% ANI and ≥50% aligned fraction. Zero bins are resolved by a culturomics genome that lacks such a neighbor. CheckM2 1.0.1 has no binary wheel here; installing it tried to compile SciPy 1.11.1 and failed because there is no C++ compiler. CheckM2 was not run.

metaFlye on SRR16328990 (2,000,001,816 bp) reached 12,186,088 kB RSS in the disjointig stage and was stopped. A full Nanopore assembly does not fit in this 16 GB machine.

## Bugs fixed while running this

- `grokbiome.mags._best` kept the single highest ANI even when that hit failed the aligned-fraction cutoff, and then discarded it, hiding a lower-ANI hit that passed both cutoffs. Passing hits are now preferred. The MAG numbers above come from fastANI, not from that function.
- The first 16S launch called `/usr/bin/time`, which is not installed. Peak RSS is read from `/proc/<pid>/status` instead. The numbers above are from the rerun.
- Shotgun mapping of SRR16329002 was started once while that FASTQ was still being written. That process was killed and the run was mapped again after the file had reached 2 Gbp. The JSON for SRR16329002 is the second run.
