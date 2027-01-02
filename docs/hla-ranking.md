# Single-library HLA ranking

Compare `gap` with `evidence_gap`. The latter excludes reference credit
and compares the reported set with the strongest sequence-only competitor
among passing sets, even beyond the display limit. A negative value means
a different set led on sequence evidence. A reported pair with a margin
of at least 0.01 but a sequence-only margin below 0.005 gets a
`reference_sensitive` review flag. Neither margin is a probability.


Run `flyby rank-hla` on one indexed BAM or CRAM. Use
`flyby[bam]` for CRAM, with the correct reference and build.

```sh
flyby rank-hla --bam sample.bam --assay wes --platform short \
    --genome-build GRCh37 --calibration benchmarks/hla_wes_grch37.json -o rank.json
flyby rank-hla --bam sample.bam --assay wgs --platform hifi -o hifi.json
flyby rank-hla --bam cells.bam --assay scRNA --platform ILMN --summary -o cells.json
```

Python exposes the same interface through
`flyby.rank_hla("sample.bam", assay="rna", platform="ont")`.
Provide a local `hla_fasta` or use the pinned default reference.
Reports contain potentially identifying allele information. Control access.

For scRNA, Flyby requires corrected cell and UMI tags. It takes one primary
read per cell and UMI per locus. Check `molecule_counts` for missing tags
or sparse coverage. See the [assay and platform guide](patient.md#one-entry-per-specimen).
This path is experimental and has synthetic test coverage only.

## How to read the output

Each locus contains the reported two-field names and a status. A `pair`
is provisional. A `single` leaves the second allele unresolved. In a
`tied` result, calls contain only names shared by all best sets. Never
interpret the first displayed member of a tie as a unique winner.
`fallback` denotes a sparse-path call, and `insufficient` denotes no call
without a ranked result.

- `alternatives` lists eligible unordered sets. `screened` lists sets for
  which no shortlisted template combination passed. The reason describes
  the highest-scoring rejected template. Each list defaults to five entries
  and accepts `--limit` from 1 through 25. Compare the two list lengths with
  `eligible_sets` and `screened_sets` for truncation.
- `fragments` is weighted support. Read ends are linked for WES and a
  long read can be divided into fractional votes. `reciprocal_gain` and
  `word_gain` are gains over the stronger member. `evidence_score` combines
  read and word support, while `score` includes reference adjustments.
  The `gap` is between the top two distinct eligible sets, even if only
  one is displayed. A larger score has no direct probability interpretation.
- `evidence_tie` flags equal aggregate read and word support for the top
  and another eligible set. Different positions can yield the same total.
  `top_ties` counts ties after adjustments. Synonymous sequences compete
  before collapsing by reporting set.
- The optional calibration table predicts an exact set at the level of
  a group of similar calls. It includes its numerator and denominator.
  The example table is specific to the baseline short-read WES model,
  GRCh37 and the exact reference FASTA digest. The command rejects a model,
  reference, assay, platform or build mismatch. Unsupported calls have
  null confidence. Matching those fields cannot guarantee transportability
  to another capture kit, disease state or population.

## Reuse a reference index

```sh
flyby rank-hla --bam genome.bam --assay wgs --platform short \
  --hla-cache "$HOME/.cache/flyby/hla" --realign -o ranked.json
```

Pass `hla_cache=...` to `rank_hla` or `profile_patient` in Python. The first run
builds one local NumPy archive per requested locus. Later processes verify
the input FASTA digest and reuse the normalized sequences, family weights
and 21-mer index. The key includes the index format and mhcgnomes version.
Changing a reference creates a new index. Archives contain the reference
data, never sample observations. Use a trusted writable directory, protect
it like the FASTA itself and remove unused archives to reclaim space.
The three genomic archives for IPD 3.65.0 used about 328 MiB here.
Truncated archives are rebuilt. Each write uses a temporary file in the
destination directory and atomic replacement. Without this option the
reference cache lasts only for the current process.

## Recheck uncertain calls

The experimental checks preserve the baseline `calls`, `status`
and ranked lists. Inspect the nested result before using a proposed change.
Neither check supplies a calibrated probability. See [0.2.29](evidence-cycle.md#results-in-0229) and [0.2.30](multimodal-hla.md).

```sh
python -m pip install 'flyby[realign]'
flyby rank-hla --bam exome.bam --assay wes --platform short --realign -o exome.json
flyby rank-hla --bam genome.bam --assay wgs --platform ont --extend-ont -o genome.json
```

- `loci.HLA-B.realignment` reopens the WES interval for two to ten
  eligible pairs within 0.005 of the best score. It skips singletons and
  larger ties. For each pair, use the best passing template combination
  from the first search. Search both orientations on each reference by
  infix edit distance capped at four per end. Up to three edits must leave
  one of four non-overlapping seeds intact. Use each matching seed to
  bound the search. As in the word index, N separates sequence stretches.
  Exclude fragments with more than two stretches or one shorter than 35
  bases. Both ends must fit the same template. This does not model insert
  size or base quality. A fragment counts only when one pair explains it
  within two edits and some other pair fits worse. Charge up to two excess
  edits per fragment per pair. A margin of at least two over the runner-up
  yields `agrees` or `revised`, otherwise `inconclusive`. Even one informative
  fragment can be decisive. The nested list reports the full small set
  regardless of the displayed baseline limit. Do not combine this option
  with `--rescue` or calibration.
- In 0.2.30 short-read WGS and WES at HLA-B have
  a second trigger. After collapsing passing template pairs, find the
  unique best set by unadjusted sequence score across **all** eligible
  sets before applying the display limit. It must share one name with a
  uniquely ranked pair, explain at least three more fragments and cover at
  least one additional weighted word. Compare these two pairs directly.
  WGS uses this trigger alone. WES uses it only with one set in the
  original 0.005 window. The same edit-margin rule applies. The nested
  result records `basis` as `sequence_evidence` and includes the challenger.
  WES links mates within the interval. WGS uses separate read ends.
  This check can introduce errors and remains opt-in.
- `ont_extension` is available at each locus for ONT WGS. A singleton can
  gain a second allele only if the unique leading rejected pair contains
  the original name, adds 0.10 score, explains two additional weighted
  fragments over the best singleton and adds at least 50 weighted words
  and two reciprocal fragments. The nested `changed` field flags the
  proposal. The alternative is visible even when `--limit 1` is used.
  The separate [joint rule](joint-hla.md) requires another normal assay.

## Independent checks

We froze scoring and cohort membership before examining evaluation
accuracy. [Manifest and reproduction](../benchmarks/README.md#ranked-class-i-validation).
Truth comes from [independent typing of 1000 Genomes donors](https://journals.plos.org/plosone/article?id=10.1371/journal.pone.0097282).
Require both alleles to resolve to two fields at a locus. Single-name
truth sets count once. An unresolved top tie fails strict exactness. Top
five measures whether a set was represented among five eligible alternatives.
Partial-label cohorts contribute only resolved loci. Missing labels are
reported separately.

| Data | Donors | Exact A | Exact B | Exact C | Exact loci | Top five | Matched / expected | Matched / called |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| WES calibration | 20 | 18/20 | 16/20 | 17/20 | 51/60 | 58/60 | 105/113 | 105/111 |
| WES evaluation | 20 | 18/20 | 15/20 | 14/20 | 47/60 | 55/60 | 99/112 | 99/110 |
| WES enriched | 7 | 1/1 | 5/7 | 2/2 | 8/10 | 9/10 | 16/19 | 16/17 |
| PacBio HiFi WGS | 9 | 2/2 | 4/4 | 6/6 | 12/12 | 12/12 | 23/23 | 23/23 |
| ONT WGS | 32 | 3/7 | 10/11 | 16/21 | 29/39 | 32/39 | 61/71 | 61/70 |

Only one donor in each long-read group had labels at all three loci.
Fifteen HiFi and 57 ONT loci had insufficient labels. One HiFi donor
also appears in WES evaluation. Never pool the rows into a donor count.
The platform cohorts differ and do not establish a platform ranking.
Median elapsed times in one warm process were 1.09 s per evaluation
exome, 1.40 s per HiFi genome and 1.60 s per ONT genome on already
extracted slices. These exclude extraction and first-load cost.

Of the alleles in the worldwide intermediate category of the
[CIWD catalog](https://github.com/nmdp-bioinformatics/CIWD/tree/3c12d4f884219ba6fb77b93a43b65492e3a6ee35),
Flyby recovered five of seven in enriched WES and zero of two in ONT.
The HiFi set had none. No numerical rarity threshold was tested.
No broad claim about rare alleles, long-read RNA or long-read WES follows.

### HLA-B decision

A new short-read WES experiment allowed support gains over the best
singleton of at least 1% and four fragments, plus at least 14 weighted
words, reciprocal gain of at least six and a quarter of the square root
of singleton support, and score improvement of at least 0.01.
It improved exact B sets from 41 to 42 among 49 exposed exomes. In
independent WES evaluation it **lost** one exact B (15 to 14), reduced
complete donors from 11 to 10 and did not increase top-five recall.
The experimental `--rescue` switch exists for replication. Leave it off.
A development trial penalizing missing sequence between well-covered
flanks also produced regressions. These results argue for collecting
independent evidence before changing a close call.

### Reliability

We separated singletons, aggregate ties and margins below 0.01 from the
remaining ranked pairs. We excluded top ties and cases without a gap.
With at least ten observations per bin, the estimate is (correct + 1)
divided by (total + 2). The two training bins had 38/43 and 13/14 exact
sets. Evaluation gave 35/43 and 12/15 exact sets respectively. Two of
60 evaluation loci were unscored ties. Brier score over 58 predictions
was 0.1572 versus 0.1587 for one smoothed training rate. The estimates
were optimistic and the strata did not reliably separate errors. There
is no validated high-confidence threshold. Seventeen of 20 evaluation
donors were from the CHB/JPT group. Larger and more diverse independent
cohorts are needed before using confidence to automate decisions.

## HLA-B using alternative word lengths

In 0.2.27 we evaluated shorter exact matches to recover evidence near
mismatches and longer matches to disambiguate similar alleles. On the
49 development exomes, 15-base matches corrected one HLA-B call and lost
another. The 31-base arm made no net gain either. Each arm was exact at
41/49. A conditional check restricted changes to paired sets tied on
21-base aggregate support. It required each set in both top-ten lists
and a unique 15-base winner with greater fragment support and evidence
score. It improved one development result without a regression.

We froze the rule before an additional [60 exomes from 11 study groups](../benchmarks/hla_b.tsv).
This test includes only HLA-B. The comparison uses exact unordered
two-field sets and independently resolved labels as above.

| Word length | Exact | Expected set in top five | Gained vs 21 | Lost vs 21 |
|---|---:|---:|---:|---:|
| 21 bases | 48/60 | 54/60 | 0 | 0 |
| 15 bases | 48/60 | 54/60 | 0 | 0 |
| 31 bases | 48/60 | 54/60 | 1 | 1 |
| Conditional | 48/60 | 54/60 | 0 | 0 |

All four approaches recovered 101/113 expected names with 111 called.
The conditional rule changed no results. There was one tied locus per
arm. Six of the 12 incorrect standard calls had an exact set among the
first five alternatives. Changing the word length alone did not improve
accuracy on this cohort, so the production scorer retains 21 bases.
The [reproduction instructions](../benchmarks/README.md#independent-hla-b-word-length-test)
keep this comparison separate from patient inference.
