# Blind class I HLA typing across DNA and RNA in Flyby 0.2.22

> See the [0.2.24 exome evaluation](hla-wes.md) for updated WES results,
> including 32 additional donors and a direct caller comparison.

Flyby recovered **52 of 64 expected alleles from exomes, 56 from genomes and
60 from RNA** in 12 additional donors. The corresponding 0.2.21 results were
16, 22 and 54. Only four donors had the entire HLA-A, B and C genotype
correct in all three libraries. Supply independent typing for allele-level
work. An unresolved second allele cannot establish homozygosity or loss.

## Matched short-read evaluation

The [manifest](../benchmarks/hla_assays.tsv) holds the next six eligible
CEPH donors and six YRI donors after the [previous split](hla-benchmark.md).
We selected the first RNA filename in sorted order per donor and required
resolvable two-field DNA labels at all three loci. No donor overlaps the
previous 32. We used [1000 Genomes](https://www.internationalgenome.org/faq/what-are-the-different-data-collections-available-for-1000-genomes/)
phase 3 WES and high-coverage WGS, [GEUVADIS RNA](https://www.ebi.ac.uk/biostudies/arrayexpress/studies/E-GEUV-1)
and separate [Sanger typing](https://pubmed.ncbi.nlm.nih.gov/24988075/)
from the [2014 table](https://ftp.1000genomes.ebi.ac.uk/vol1/ftp/technical/working/20140725_hla_genotypes/20140702_hla_diversity.txt).

Each assay was run separately on the same files for both versions. We
froze the caller and benchmark before evaluating the new method on these
donors. The caller received one alignment and the full genomic or coding
[IPD 3650 reference](https://github.com/ANHIG/IMGTHLA/tree/3650). We used
the primary locus intervals with 2 kb flanks and included the named
class I HLA contigs in the WGS slices. These inputs exclude unmapped reads
and other alternate scaffolds. The benchmark uses RNA and exome
alignments to GRCh37 and genomes aligned to GRCh38.

A repeated allele counts once per locus. Recall includes every expected
allele, including at empty loci. Precision divides the matches by all
reported alleles. An exact locus has no extra or missing allele. A complete
donor has three exact loci within that assay.

| Assay | Version | Recall | Precision | Exact loci | Empty loci | Complete donors |
|---|---|---:|---:|---:|---:|---:|
| WES | 0.2.21 | 16/64 (25.0%) | 16/58 (27.6%) | 3/36 | 4 | 0/12 |
| WES | 0.2.22 | 52/64 (81.3%) | 52/62 (83.9%) | 24/36 | 2 | 4/12 |
| WGS | 0.2.21 | 22/64 (34.4%) | 22/46 (47.8%) | 5/36 | 5 | 0/12 |
| WGS | 0.2.22 | 56/64 (87.5%) | 56/61 (91.8%) | 28/36 | 1 | 6/12 |
| RNA | 0.2.21 | 54/64 (84.4%) | 54/64 (84.4%) | 25/36 | 1 | 4/12 |
| RNA | 0.2.22 | 60/64 (93.8%) | 60/66 (90.9%) | 30/36 | 0 | 8/12 |

| Assay | Exact A | Exact B | Exact C | Donors gaining / unchanged / losing matches | Recall gain, points (95% interval) |
|---|---:|---:|---:|---:|---:|
| WES | 9/12 | 7/12 | 8/12 | 12 / 0 / 0 | +56.3 (44.3 to 67.2) |
| WGS | 8/12 | 11/12 | 9/12 | 11 / 1 / 0 | +53.1 (41.0 to 64.6) |
| RNA | 11/12 | 11/12 | 8/12 | 4 / 7 / 1 | +9.4 (0.0 to 20.0) |

We resampled six donors with replacement within each group, retaining
the paired results, then divided the total difference in matches by
the resampled number of expected alleles. Intervals use the 2.5th and
97.5th percentiles of 10,000 draws with NumPy seed 22. RNA lost one
correct call in one donor and its interval includes zero. Relatedness,
selection for resolvable labels, small sample size and older nomenclature
limit generalization. All expected alleles in this group are represented
in the [CIWD common subset](https://github.com/nmdp-bioinformatics/CIWD).
The caller does not use that list.

Running 0.2.22 on the primary WGS intervals alone gave 45/64 matches
and 17/36 exact loci. Adding the HLA contigs raised those counts to 56
and 28. The 0.2.21 extractor ignored the named contigs. The full-input
OpenMP and NumPy runs agreed on the per-donor metrics.

## Additional libraries

| HG002 library | 0.2.21 recovered | 0.2.22 recovered | 0.2.22 exact loci |
|---|---:|---:|---:|
| Oslo short-read exome | 2/6 | 6/6 | 3/3 |
| Illumina 2×250 WGS | 5/6 | 6/6 | 3/3 |
| PacBio HiFi Revio WGS | 5/6 | 6/6 | 3/3 |
| ONT ultra-long WGS | 4/6 | 6/6 | 3/3 |

The four [Genome in a Bottle libraries](https://ftp-trace.ncbi.nlm.nih.gov/ReferenceSamples/giab/data/AshkenazimTrio/HG002_NA24385_son/)
share one donor. All six calls agree with the [separate amplicon report,
page 33](https://downloads.pacbcloud.com/public/dataset/pbAmpliconAnalysis_HLA/NGSEngine_HiFi_typing.pdf#page=33).
The report marks the calls unreviewed. The labels also agree at this
resolution with [HiCanu supplementary table 10](https://genome.cshlp.org/content/suppl/2020/09/02/gr.263566.120.DC1/Supplemental_Material_.pdf#page=35).
These results do not estimate platform-wide accuracy.

Earlier donors are regression checks. On the 24 previous RNA evaluation
donors, 0.2.22 recovered 118/132 expected alleles, 118/133 calls were
correct, 55/72 loci matched exactly and 9/24 donors were complete.
The COLO829 tumor and normal exomes increased from 3/5 to 5/5 each.
The short RNA library and both PacBio Kinnex libraries retained 5/5,
using the [COLO829 comparison labels](benchmarks.md).
HCC1395 had conflicting DNA results, so we excluded it from accuracy
totals. One of five calls differed between ONT direct RNA and the two
ONT cDNA libraries and PacBio RNA. This is an unresolved HLA-C discrepancy.

## Long-read capture simulation

No suitable independently typed long-read WES cohort was available for
this comparison. The [capture simulation](../benchmarks/hla_capture.py)
draws 40 genomic fragments per allele, each 1.2 to 2.2 kb long before errors.
A coding 31-mer shared with the genomic sequence anchors each fragment,
which retains introns. Reads can be on either strand. At each base half of
the simulated error events are substitutions, a quarter insertions and a
quarter deletions. The model does not reproduce platform error profiles,
mapping artifacts, bait failures or allelic dropout.

Development used seed 222. A fresh seed 1741 gave six pairs per locus,
nine of the 18 pairs containing one template outside the common set.
Both versions received the full genomic panel and identical reads.

| Error probability | Previous matches | New matches | Previous exact pairs | New exact pairs |
|---|---:|---:|---:|---:|
| 0.1% | 31/36 | 35/36 | 13/18 | 17/18 |
| 5% | 30/36 | 36/36 | 13/18 | 18/18 |

The new method recovered all nine outside-common alleles at both settings.
It returned 35 calls in the first run and 36 in the second. Variation of one
call in this small simulation cannot rank technologies or error rates.
The earlier short RNA challenge with seed 8761 retained 29/30 exact pairs.

## How the search works

[OptiType](https://academic.oup.com/bioinformatics/article/30/23/3310/206910)
and [T1K](https://pmc.ncbi.nlm.nih.gov/articles/PMC10519407/) motivated
scoring the number of reads explained jointly by a pair.
[arcasHLA](https://academic.oup.com/bioinformatics/article/36/1/33/5512361)
uses groups of reads compatible with the same alleles.
[HLA*LA](https://academic.oup.com/bioinformatics/article/35/21/4394/5426702)
uses graph alignments and [SpecHLA](https://pmc.ncbi.nlm.nih.gov/articles/PMC10545945/)
uses local assembly and phasing. Flyby takes a narrower approach for a
small, fast, two-field search. We did not benchmark those programs head to
head or evaluate de novo allele reconstruction.

1. Extract primary reads including HLA contigs belonging to the requested
   locus. Never treat an alignment target as the answer. Keep all distinct
   synonymous templates. Count each canonical 21-mer once per read and
   remember which words occurred together. Reads are counted separately
   even for paired libraries.
2. Use the 95th percentile of recurrent word counts as the depth scale.
   Retain the previous scorer for sparse evidence, short panels, class II
   and nondefault word lengths. The new path needs a depth scale of at
   least 5 for DNA or 30 for RNA and a best hit covering at least 25% or
   75% of the typical number of genomic or coding words, respectively.
3. Rank templates by weighted support, coverage and what each adds to
   the lead candidate. Also consider the fraction of each template
   covered and residual support without a reference preference. This
   rescued shorter genomic entries that raw hit counts had buried behind
   hundreds of longer records in the development simulation. A large tie
   that pushes the shortlist over 768 templates uses the old scorer.
4. Intersect packed sets of compatible templates within a read. If a long
   read has conflicting evidence, try windows of 160 supported words and
   share a single vote by window length. Drop windows with fewer than five
   words. Collapse equal compatibility sets before evaluating pairs.
5. Add joint read support relative to the best singleton to half the
   depth-weighted word union relative to typical template size. Shared
   evidence counts once. Penalize missing or excess RNA sequence.
   When a nearly complete explanation is unavailable, each doubling of a
   family's distinct reference sequences adds 0.004 for DNA or 0.008 for
   RNA, capped at six doublings. Identical sequences share the preference.
   This heuristic can favor well-studied families in ambiguous data.
6. Require the second allele to improve on the best single explanation,
   including at least eight additional effective words over either member.
   The minimum read improvement is the configured floor and 10% of the
   best read support for DNA, relaxed to 2% for RNA or nearly complete
   explanations. For close pairs with fewer than 100 extra effective words,
   require 10% read support over either member unless the data have a
   nearly complete explanation. Report only names common to tied winners.

Thresholds are heuristics developed on earlier donors and simulations.
A shortlist can miss an allele. Missing coverage, identical observable
sequence, silencing and alleles absent from the catalog can leave multiple
answers consistent with all the reads. Scores are provisional and are
not calibrated probabilities. The next validation needs new donors with
independent long-read and rare-allele labels.

## Runtime

Median elapsed seconds for extraction, blind A/B/C typing and counting on
the 12 matched donors with NumPy and the reference FASTAs preloaded.
The first use of each word index is included.

| Assay | 0.2.21 | 0.2.22 |
|---|---:|---:|
| WES | 3.07 | 1.05 |
| WGS | 1.28 | 1.21 |
| RNA | 9.66 | 8.53 |

A separate HLA-B measurement used the same extracted reads for both
versions. Each value is the median of three warm calls in seconds after
one warm-up. Reference parsing, extraction and final counting are excluded.

| Library | Reads | 0.2.21 | 0.2.22 |
|---|---:|---:|---:|
| HG002 WES | 4,171 | 0.732 | 0.356 |
| HG002 Illumina WGS | 2,056 | 0.433 | 0.325 |
| HG002 HiFi WGS | 73 | 0.396 | 0.373 |
| HG002 ultra-long ONT WGS | 51 | 0.359 | 0.390 |
| GEUVADIS NA11995 | 161,947 | 1.277 | 0.522 |
| COLO829 Kinnex SMAFI23EHXSO | 5,136 | 1.165 | 1.207 |
| HCC1395 ONT direct RNA SRR23456709 | 3,207 | 0.647 | 0.566 |

These are local observations on an Apple M1 Pro with concurrent checks.
Some long-read timings increased. The read signatures are sample-local
and their memory use grows with the number and length of distinct patterns.
See the [reproduction instructions](../benchmarks/README.md#matched-wes-wgs-and-rna).
