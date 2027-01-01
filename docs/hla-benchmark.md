# Blind HLA typing on independent RNA samples in 0.2.21

For current results, see the [0.2.22 matched DNA and RNA benchmark](hla-assays.md).
The 24 evaluation donors below later became a regression cohort.

**Use independently supplied genotypes for allele-level analysis.** In
0.2.21 blind RNA typing recovered 106 of 132 expected two-field alleles
(80.3%) with the full reference, up from 23 (17.4%). The correct set was
recovered at 45 of 72 loci. Only **4 of 24 donors** matched at all three
loci. HLA-B remains the main source of missed alleles.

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
We compared 0.2.21 with the 0.2.19 results. The scoring code, public
manifest and donor benchmark were identical in 0.2.19 and 0.2.20. Each
expected two-field allele contributes once per donor and locus.
A repeated allele counts once. An exact set requires every distinct expected
allele and no extras. A singleton cannot demonstrate homozygosity. Unresolved
loci still contribute their full denominator. A complete donor has three exact
sets. The analysis does not measure copy number, loss, expression or phasing.

The primary comparison used all class I templates from [IPD 3650](https://github.com/ANHIG/IMGTHLA/tree/3650).
The sensitivity analysis kept all synonymous templates of two-field A/B/C
entries labelled common in the worldwide TOTAL column of [NMDP CIWD 3.0](https://github.com/nmdp-bioinformatics/CIWD/tree/3c12d4f884219ba6fb77b93a43b65492e3a6ee35).
This is the same panel for every donor. It is a restricted comparison, with
no replacement of missing truth alleles and no change to Flyby's defaults.
On the eight development donors, the previous full panel recovered 14/45
expected alleles and the previous restricted panel recovered 33/45.

## Held-out results

| Version and panel | Expected recovered | Correct among called | Exact loci | Empty loci | Complete donors |
|---|---:|---:|---:|---:|---:|
| Previous full | 23/132 (17.4%) | 23/124 (18.5%) | 3/72 | 3 | 0/24 |
| **0.2.21 full** | **106/132 (80.3%)** | **106/130 (81.5%)** | **45/72** | **1** | **4/24** |
| Previous common only | 97/132 (73.5%) | 97/123 (78.9%) | 39/72 | 4 | 3/24 |
| 0.2.21 common only | 120/132 (90.9%) | 120/130 (92.3%) | 59/72 | 0 | 12/24 |

| Locus or group | Previous full recovered | 0.2.21 full recovered | 0.2.21 full exact loci |
|---|---:|---:|---:|
| HLA-A | 13/45 | 42/45 | 21/24 |
| HLA-B | 8/44 | 29/44 | 9/24 |
| HLA-C | 2/43 | 35/43 | 15/24 |
| CEPH | 8/64 | 52/64 | 24/36 |
| YRI | 15/68 | 54/68 | 21/36 |

All 24 donors gained at least one correct allele with the full panel.
The number of exactly matched loci improved in 23 donors and was unchanged
in one. The improvement in allele recall was 62.9 percentage points.
A paired donor bootstrap gave a 95% percentile interval of 56.6 to 68.8
points. We resampled 12 donors with replacement in each group, used the
same donors for both versions and recomputed the ratio of total matches
to total expected alleles. We used 10,000 replicates with NumPy seed 21.
That interval describes variability within this selected cohort.

Of 60 loci with two distinct expected alleles, 40 matched exactly, six
returned only one candidate (all HLA-B) and one returned none. At six of
the 12 loci with one distinct expected allele, Flyby reported an extra
candidate. Only five singletons agreed exactly. These errors matter for
any attempt to use inferred genotypes for allele balance or loss.

All 132 expected alleles happened to be in the common panel. Two development
alleles were outside it. The restricted comparison favors that panel and
cannot measure missed alleles outside the catalog. Sample size, possible
relatedness, selection for resolvable DNA labels, older nomenclature,
expression imbalance and mapping bias also limit interpretation. The RNA
benchmark cannot validate clinical typing or tumor-specific allele loss.

## What changed in 0.2.21

The previous RNA search counted each recurrent 21-mer equally once it
cleared 10% of the locus depth scale. On the eight development donors,
coverage varied enough to exclude real sequence in weakly expressed
regions. Some reference insertions also gained an advantage when Flyby
used the longest entry to measure missing sequence.

The new search runs automatically for an unresolved HLA-A, B or C locus
in bulk RNA. It still sees the full panel and retains distinct synonymous
templates until after scoring. It does not receive the donor ID, group,
DNA genotype or CIWD category. The single-locus Python interface uses
`rna=True`. Supplied typing, genomic DNA, single-cell discovery and class II
keep their previous behavior.

1. Count each canonical word once per read. Use the 95th percentile of
   recurrent word counts as the depth scale. Keep the original scorer when
   this is below 30, the median template has fewer than 500 distinct words,
   or the best hit count is below 75% of that median.
2. Require the larger of the configured minimum (default three reads) and
   0.5% of the scale. Weight by the square root of relative depth, capped at
   one and rounded to eighths with a floor of one eighth. Score the union
   of the two word sets so shared evidence counts once.
3. Retain templates with at least 85% of the best hit count. Charge half a
   word for each unsupported or missing word relative to the larger of
   template and median size. Charge one more for each excess word above
   the median. When nearly complete templates can explain all but ten
   effective words, score those templates without reference preferences.
4. Otherwise, give a two-field family four words of credit for each
   doubling of its distinct reference sequences, capped at 24. This is a
   heuristic for ambiguous data. Submission and sequencing biases can
   favor better documented families. Identical evidence masks share one
   score and cannot be distinguished by the number of names.
5. Compare the top 128 masks by each of single-template fit, penalized
   contribution beyond the leading template and template cost, retaining
   boundary ties. A pair must gain at least ten effective words over either
   member and ten score units over the best single explanation. Resolve
   ties only with spanning reads or the names common to the tied solutions.

These choices came from the eight development donors and simulated
controls. The development result went from 14/45 to 42/45 recovered
alleles, with 20/24 exact loci and 5/8 complete donors. We froze the
scoring code before running the 24 evaluation donors. We already knew
their aggregate baseline performance. Future tuning needs fresh donors
for a new independent estimate.

Both COLO829 Kinnex libraries again recovered all five expected alleles,
including the B*08:01:04 coding template. Their shared donor is outside
the two GEUVADIS splits.

## Checks outside the common set

The [simulation](../benchmarks/hla_challenge.py) pairs a coding template
from a family outside the common set with a common partner. It selects
only families represented by one distinct sequence for the first partner.
Each seed gives ten pairs per locus. We sampled 100-base reads, introduced
a substitution in 20% of them, and alternated equal support (1,400 reads
each) with an imbalance (400 versus 1,400). Both scorers search the full
reference.

| Simulation seed | Previous exact pairs | New exact pairs |
|---|---:|---:|
| 433, development | 30/30 | 30/30 |
| 8761, after freezing | 28/30 | 29/30 |

An earlier prototype needed perfect coverage before it would set aside
the family preference. It recovered only 8/30 pairs on the development
simulation. Allowing a few missing terminal words fixed that regression.
The new scorer omitted one allele on the second seed. These are artificial
reads drawn from known templates. They cannot measure performance on
unrepresented alleles, mapping failures or actual rare-allele carriers.

## Single-locus performance

The 0.2.21 HLA-B check with `--rna` recovered B*15:03 and B*53:01 in
GEUVADIS NA18505 and B*08:01 and B*40:02 in COLO829. First / median
warm search times on the short and long libraries below were 2.251 /
0.750 s and 2.797 / 1.255 s respectively. Typed assignments agreed with
the Python reference. Other local checks ran concurrently, so these
observations are unsuitable for estimating a precise speedup.

### Historical 0.2.19 timings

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
