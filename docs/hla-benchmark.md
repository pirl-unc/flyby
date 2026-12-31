# Blind HLA typing on independent RNA samples

**Use independently supplied genotypes for allele-level analysis.** The default
search recovered only 23 of 132 expected two-field alleles on 24 held-out
donors. It agreed on the entire candidate set at 3 of 72 loci. The recovery
of five COLO829 alleles in two libraries from the same donor did not generalize.

## What was measured

[GEUVADIS E-GEUV-1](https://www.ebi.ac.uk/biostudies/arrayexpress/studies/E-GEUV-1)
provides RNA alignments. The separate [2014 1000 Genomes DNA typing study](https://www.internationalgenome.org/category/genotypes/)
provides the comparison labels in its [public table](https://ftp.1000genomes.ebi.ac.uk/vol1/ftp/technical/working/20140725_hla_genotypes/20140702_hla_diversity.txt).
We selected one indexed BAM per donor in filename order. We kept CEPH and YRI
records with both DNA fields present for A, B and C and numeric alternatives
that agree at two fields. Within each group we used the first four eligible
IDs for development and the next twelve for evaluation. The 32 source filenames
and mapped slice counts are [fixed](../benchmarks/geuvadis.tsv). Download
and [reproduction commands](../benchmarks/README.md#independent-rna-typing)
are separate from the benchmark.

Flyby searched each GRCh37 locus with 2 kb flanks, without a supplied genotype.
We evaluated the unchanged 0.2.18 scoring rule with batched word counting in
0.2.19. Each expected two-field allele contributes once per donor and locus.
A repeated allele counts once. An exact set requires every distinct expected
allele and no extras. A singleton cannot demonstrate homozygosity. Unresolved
loci still contribute their full denominator. A complete donor has three exact
sets. The analysis does not measure copy number, loss, expression or phasing.

The first run used all class I templates from [IPD 3650](https://github.com/ANHIG/IMGTHLA/tree/3650).
The sensitivity analysis kept all synonymous templates of two-field A/B/C
entries labelled common in the worldwide TOTAL column of [NMDP CIWD 3.0](https://github.com/nmdp-bioinformatics/CIWD/tree/3c12d4f884219ba6fb77b93a43b65492e3a6ee35).
This is the same panel for every donor. It is a restricted comparison, with
no replacement of missing truth alleles and no change to Flyby's defaults.
On the eight development donors, the full panel recovered 14/45 expected
alleles and the restricted panel recovered 33/45.

## Held-out results

| Panel | Expected recovered | Correct among called | Exact loci | Empty loci | Complete donors |
|---|---:|---:|---:|---:|---:|
| Full IPD | 23/132 (17.4%) | 23/124 (18.5%) | 3/72 | 3 | 0/24 |
| Common only | 97/132 (73.5%) | 97/123 (78.9%) | 39/72 | 4 | 3/24 |

| Locus or group | Full IPD recovered | Common only recovered |
|---|---:|---:|
| HLA-A | 13/45 | 40/45 |
| HLA-B | 8/44 | 23/44 |
| HLA-C | 2/43 | 34/43 |
| CEPH | 8/64 | 45/64 |
| YRI | 15/68 | 52/68 |

All 132 expected alleles happened to be represented in both panels. This
favors the restricted comparison. Two development-set alleles were absent
from that panel. Restricting the search prevents it from returning excluded
alleles, so this result cannot justify a common-only default. HLA-B was
particularly difficult even with the smaller panel. The full and restricted
runs returned only one candidate for 10 and 7 heterozygous loci respectively.

Small sample size, possible relatedness, selection for resolvable DNA labels,
older nomenclature, expression imbalance and mapping bias all limit interpretation.
Neither panel constitutes validated clinical typing. No genotype inferred by
this benchmark should be used to infer allele loss.

## Single-locus performance

On an Apple M1 Pro with Python 3.12.6, NumPy 2.5.5 and Parakeet 2.2.0,
using four OpenMP threads, the HLA-B reference had 9,482 distinct templates.
The short library was GEUVADIS NA18505 (66,721 reads, 4,968,305 bases).
The long library was [SMaHT](https://data.smaht.org/) COLO829 Kinnex
SMAFI23EHXSO (5,136 reads, 7,809,674 bases). The preselected counting pairs
were B*15:03 and B*53:01, and B*08:01 and B*40:02, respectively. Times in
seconds show first invocation and median of three warm repeats in a process.
Disk caches were not flushed. Background activity can affect these observations.

| Stage | Short first / warm | Long first / warm |
|---|---:|---:|
| Class I and II FASTA parsing | 16.904 / 0.00030 | 16.639 / 0.00024 |
| HLA-B extraction | 0.062 / 0.048 | 0.047 / 0.028 |
| Blind inference on extracted reads | 2.316 / 0.888 | 2.604 / 1.232 |
| Reference encoding and index within inference | 1.419 / 0.00052 | 1.378 / 0.00050 |
| Word counts within inference | 0.591 / 0.581 | 1.031 / 1.038 |
| Remaining setup and scoring within inference | 0.307 / 0.309 | 0.196 / 0.193 |
| Typed OpenMP including extraction | 1.249 / 0.067 | 0.844 / 0.039 |
| Typed Metal including extraction | 1.257 / 0.064 | 1.251 / 0.038 |

Warm OpenMP counting reached 992k and 133k reads/s (73.9M and 201.6M bases/s).
Metal reached 1,048k and 135k reads/s (78.0M and 205.4M bases/s). Peak process
RSS including parity checks was 583 and 650 MiB on OpenMP, 580 and 688 MiB on
Metal. Both backends matched each Python read assignment with silent device
fallback disabled. The small differences do not support changing automatic
dispatch. Clonality still uses NumPy float64 when Metal is requested.

The 0.2.18 warm blind medians were 1.457 s and 1.318 s. Batching repeated
sequences preserved both candidate sets. The short-read set B*15:54 and
B*51:02 missed both expected alleles, whereas the Kinnex set matched both.
