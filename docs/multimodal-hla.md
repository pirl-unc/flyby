# Matched DNA evidence in 0.2.30

Joint typing recovered more exact sets from mixed sequencing technologies.
It still sometimes loses to a single library. Use the independent calls,
review flags and [per-run differences](joint-hla.md#comparing-independent-libraries-in-0230)
when interpreting a provisional result. No automatic confidence threshold
or inferred homozygosity follows from agreement.

## Speed on local slices

These are Python 3.12 wall times on one machine. Timing starts after imports
and includes local alignment reads. Downloads and extraction are separate.
The first measurement in each process includes loading the reference.

| Operation | Comparison | Updated |
|---|---:|---:|
| First A/B/C exome ranking in a fresh process | 14.33 s without a disk index | 0.76 s with an existing index |
| Median of the next ten rankings | 0.63 s | 0.61 s |
| Median warm HLA-B on exomes triggering alignment | 1.32 s | 0.23 s |

We repeated the [11-slice ranking check](evidence-cycle.md#short-read-exome-hla-b)
at limit ten. All reports matched the previous version, including ordered
alternatives and ties. The startup comparison uses one run per configuration.
The first cache build still pays parsing, indexing and write costs. The
[reference index](hla-ranking.md#reuse-a-reference-index) stores no observations.

For the last row we used the seven triggered exomes from the previous
55-family evaluation in lexical order, omitting the first for warm timing.
Both processes used the same saved reference and scorer. We substituted
the previous edit-distance routine for the comparison. The new implementation
indexes seed positions once per set of candidate templates and aligns each
distinct matching window once per read end and orientation. Short ends
retain the original search. All 38 previously triggered exomes produced
identical realignment reports. This comparison does not measure throughput
on whole files or relative speed against other callers.

## Matched genomic libraries

We ranked 850 public alignment slices from 346 donors in 342 families,
using IPD 3.65.0 and the [benchmark manifest](../benchmarks/hla_multimodal.tsv).
All have short-read exomes and genomes. Another 151 libraries are ONT
genomes and seven are HiFi genomes. We used the donor links solely for
an offline comparison. These slices mix builds and lack the independent
markers required by the patient command. The comparison assumes separate
extractions and treats each donor as one specimen. Exactness requires the
unordered two-field set at a locus with both labels resolved. Empty calls
and unresolved ties fail. A single-name truth set is counted once.

| Cohort | Donors | Labeled loci | WES | WES checked | WGS | WGS checked | Joint | Empty joint |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| New families | 42 | 44 | 39 | 39 | 40 | 40 | 40 | 2 |
| Additional WGS | 106 | 240 | 204 | 208 | 207 | 207 | 204 | 23 |
| Paired ONT and WES | 82 | 177 | 145 | 150 | 148 | 148 | 149 | 13 |
| Previously studied Vienna ONT | 37 | 40 | 36 | 36 | 32 | 32 | 33 | 3 |
| Previously studied ONT or HiFi | 39 | 47 | 40 | 40 | 44 | 44 | 43 | 1 |
| Catalog follow-up | 40 | 36 | 26 | 26 | 23 | 24 | 24 | 5 |

WGS in the single-library columns means Illumina WGS. Joint includes
every registered library with the optional HLA-B check. The checked
columns accept the standalone proposal when revised. A joint revision
from realignment requires confirmation from other normal DNA. All six
confirmed rechecks matched the label, too few to calibrate reliability.

- We fixed the candidate and partial-support rules before obtaining the
  new-family and additional WGS measurements. The 42 new families had
  seven resolved A and 37 C loci, **no resolved B**. The joint result
  corrected two WGS sets and lost two. It recovered 79/83 expected names.
- The 106 additional genomes were new assays on previously evaluated
  exome donors. At B, WES recovered 89/106 sets, checked WES 93,
  WGS 98 and joint 95. The 82 paired donors informed development.
  On the same two inputs as [0.2.29](evidence-cycle.md#paired-ont-and-exome-evidence),
  ONT plus WES went from 134 to 144 exact sets out of 177, with 33 to
  18 empty. Errors among nonempty calls increased from 10 to 15.
  Adding short-read WGS reached 149. Checked WES alone reached 150.
- In the 39-donor long-read group, all seven HiFi donors together had
  only eight resolved loci. All eight were exact in each assay. The
  32 ONT donors had 29/39 exact ONT sets and 35/39 joint. The ONT BAMs
  in this group lack read group tags. Their links use accession metadata.
- The catalog follow-up deliberately includes partly labeled donors.
  Four families also occur in other groups. Among 13 resolved expected
  CIWD intermediate names, WES and WGS each recovered nine and joint
  recovered six. We excluded unresolved loci even when one allele was known.
  The shared truth reader now preserves complete class I labels when a
  separate row supplies only class II typing. It rejects conflicting
  resolved pairs and never combines half-genotypes from different rows.

## Which revisions survived

The original WES B realignment improved 125/156 to 131/156 in development
and 48/55 to 51/55 in the earlier evaluation. A new trigger checks whether
one competing pair improves both read and sequence coverage despite
ranking lower after reference adjustment. It added one more correct
development call (132/156) and left the 55-family result unchanged.
These exomes overlap the table above.

A broader experimental WGS trigger changed seven labeled calls. It
corrected one B and one C but lost two A and three C. Based on these
regressions we restricted the shipped option to B and rescored without
A/C revisions. The table shows that restriction, selected after evaluating
the wider experiment. We also withhold a lone tied ranking instead of
reporting the intersection as a complete genotype. Treat this as a
research comparison, with further prospective evaluation needed.

A single family had a resolvable [CIWD R](https://github.com/nmdp-bioinformatics/CIWD/tree/3c12d4f884219ba6fb77b93a43b65492e3a6ee35)
B name with available matched short-read libraries. The labeled pair
ranked third on WGS. It explained three more fragments and won the edit
comparison with 22 versus 42 excess edits across 47 informative reads.
The exome did not confirm it. The joint result did not recover the rare
name. This example informed the trigger. It is a development observation
and cannot establish performance for rare alleles.

## Patient controls

On HCC1395, all three comparisons of normal WGS, tumor WGS and ONT
cDNA passed. The fingerprint, mixture and somatic results matched
[the previous run](evidence-cycle.md#patient-checks). Tumor DNA reported
additional names at A and C and RNA reported an additional C name. The
joint result withheld B. On COLO829 all three identity comparisons passed.
B and C were corroborated and A withheld. Combining the two sources gave
six matches and nine conflicts. Flyby blocked joint typing with no loci.
These are checks of routing and disagreement reporting. They do not
establish the cause of an allele difference.

See [reproduction instructions](../benchmarks/README.md#matched-genomic-libraries).
