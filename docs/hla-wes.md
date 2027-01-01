# Blind WES typing in Flyby 0.2.24

Among 32 reserved exomes, Flyby returned the exact two-field set at all
three class I loci in **19 donors**, up from 12. HLA-B improved in five
donors and regressed in one. Six HLA-B sets remained incorrect. Use
independent typing before making allele-level interpretations.

## What changed

For blind genomic class I discovery with `--assay wes`, Flyby links
primary mates in the same region by read group, query name, opposite ends
and reciprocal positions. A fragment contributes one compatibility vote.
An unknown base between ends prevents artificial junction words. Missing
mates contribute their observed end. The final read counts still count
reads. Supplied genotypes, WGS, RNA and class II use their existing paths.

Exome capture can bury evidence of a second allele under high coverage
of shared exons. When an uninformative tie would admit more than four times
the target shortlist size, only strictly stronger entries qualify from that
ranking. Other rankings still contribute candidates. The pair scorer keeps
the previous support rule and adds a route for exomes with at least 21
additional supported words and reciprocal fragment support at least the
square root of the best singleton support. The improvement over the best
singleton must meet both the minimum read count and a 2% floor, and the
combined score must improve by at least 0.02. These are heuristic thresholds.
Overlapping words are correlated. No probability of correctness is implied.

## Frozen evaluation

We developed on the [12 matched donors](hla-assays.md), froze scoring and
thresholds, then scored the separate [exome manifest](../benchmarks/hla_exomes.tsv).
The baseline was 0.2.22. The 0.2.23 release added the benchmark without changing
typing. The same slices, full genomic IPD 3.65.0 panel and independent
[Sanger labels](https://pubmed.ncbi.nlm.nih.gov/24988075/) were used for both
versions. Each locus counts distinct two-field names, so a correct singleton
does not prove homozygosity. Exact requires every expected name and no extra
names. A complete donor has three exact loci.

| Group | Version | Exact A | Exact B | Exact C | Exact loci | Complete donors | Recall | Precision |
|---|---|---:|---:|---:|---:|---:|---:|---:|
| Evaluation | 0.2.22 | 22/32 | 22/32 | 27/32 | 71/96 | 12/32 | 160/185 | 160/181 |
| Evaluation | 0.2.24 | 27/32 | 26/32 | 27/32 | 80/96 | 19/32 | 170/185 | 170/186 |
| Enriched challenge | 0.2.22 | 2/5 | 3/5 | 3/5 | 8/15 | 1/5 | 20/28 | 20/26 |
| Enriched challenge | 0.2.24 | 3/5 | 5/5 | 5/5 | 13/15 | 3/5 | 26/28 | 26/28 |

On the evaluation split, 11 loci gained an exact match and two lost one
(one B and one C). Exact-locus accuracy rose 9.4 percentage points
(95% paired donor bootstrap interval +4.2 to +15.6). For B alone the
increase was 12.5 points (0.0 to +28.1). For each interval, resample 32
donor differences with replacement 10,000 times using NumPy
`default_rng(1741)`, averaging over loci within donors first, and report
the 2.5th and 97.5th percentiles of the means. These intervals describe
sampling variability within this selected cohort. Median elapsed time
per evaluation exome was 2.25 s before and 2.77 s after on this machine.
Other jobs were active. Repeat with controlled resources for speed claims.

The evaluation includes 24 CHB/JPT and eight YRI donors. Each challenge
donor carries at least one allele outside a worldwide CIWD common subset.
The challenge scores cover **all** their loci. Rarity and population
prevalence cannot be inferred from this selection. All these donors are
now exposed for future research. Repeating the evaluation after tuning
requires a fresh set for an independent estimate.

## Caller comparison on the 12 development exomes

| Caller | Exact B | Exact loci | Compatible loci | Ambiguous loci | Complete donors | Recall | Precision on resolved calls |
|---|---:|---:|---:|---:|---:|---:|---:|
| Flyby 0.2.22 | 7/12 | 24/36 | 24/36 | 0 | 4/12 | 52/64 | 52/62 |
| Flyby 0.2.24, mates separated | 10/12 | 28/36 | 28/36 | 0 | 6/12 | 58/64 | 58/66 |
| Flyby 0.2.24 | 10/12 | 29/36 | 29/36 | 0 | 6/12 | 59/64 | 59/66 |
| OptiType 1.5.0 | 10/12 | 30/36 | 30/36 | 0 | 7/12 | 61/64 | 61/67 |
| T1K 1.0.10 | 4/12 | 11/36 | 14/36 | 4 | 1/12 | 42/64 | 42/65 |

All callers received the same restricted pool of primary reads. Unmapped
reads and mates outside the slices were unavailable. Flyby used mapped
positions and, by default, mate metadata. For the separated run we forced
`link_mates=False` in the regional sequence reader only. Pairing gained
one exact A in aggregate and left the number of exact B calls unchanged.
The other callers received single-end FASTQ. OptiType used its bundled
references. T1K used its DNA reference built from IPD 3.65.0 with the HLA
preset and post-analysis skipped. For T1K we counted positive-quality
primary slots, resolving a slot only if all names agreed at two fields.
Compatibility allows a choice among its alternatives. Additional secondary
suggestions were excluded. The modest recall with this T1K configuration
merits checking reference preparation and native paired inputs before
drawing broader conclusions.

See [commands, scoring and cohort selection](../benchmarks/README.md#matched-caller-comparisons).
This small comparison includes Flyby's development data, and the three
pipelines retain different metadata. A general ranking needs independent
donors and each caller's native extraction workflow.
