# Evidence integration plan after 0.2.28

## Decisions to test

1. Measure warm blind ranking on the same public slices and IPD release before
   and after optimizing repeated work. Check full reports for parity including
   ties and screened candidates. Keep read data local to a run.
2. Test selective short-read HLA-B exome realignment. Revisit closely ranked
   genomic templates, retaining both mates as one fragment. Record agreement,
   losses, ties and added time against the unchanged caller. Never pick an
   allele from the evaluation labels or assume the common allele is correct.
   Use the earlier exomes for development. Freeze the selection and scoring
   rule before opening an evaluation split, remove previously seen families
   and count abstentions as failures. Require independent net gains and
   review regressions before changing the default. Keep the existing reliability
   table specific to the original scores.
3. Reuse fingerprint counts to measure directional minor-allele evidence in
   DNA relative to normal DNA. Separate conflict, possibly related samples,
   RNA, low information and technical repeats from eligible comparisons.
   Test simulated titrations, nulls, dropout and real controls. Keep any
   numerical estimate exploratory and never use it to clear a blocked pair.
4. Compare supplied somatic markers across verified libraries and visits.
   Report shared and discordant support, depth and low-power comparisons.
   Keep RNA, DNA and normal observations distinct. Apply availability and
   identity checks before drawing conclusions. Test swaps, missing coverage,
   technical material and later time points.

## Verification

Run focused tests, repository lint and the full suite, then verify the wheel
and example. Record real-data and simulated results separately. Save aggregate
results and reproduction commands without patient reads or fingerprints.

## Results in 0.2.29

### Short-read exome HLA-B

We kept the standard scorer and added [selective realignment](hla-ranking.md#recheck-uncertain-calls)
as a separate, opt-in proposal. We chose the gap and excess-edit thresholds
on the development data. Realigning a broad set of candidates could change
correct calls. We froze the narrower rule before evaluating the additional
55 families. We used mapped HLA intervals and IPD 3.65.0 genomic sequences.
Scoring requires exact unordered two-field sets. Ties fail exactness unless
the recheck resolves them. A single-name label counts once.

| WES donors | Baseline exact | With recheck | Rechecked | Gained | Lost | Correct / expected names after |
|---|---:|---:|---:|---:|---:|---:|
| 156 previously evaluated | 125 | 131 | 31 | 6 | 0 | 273/297 |
| 55 additional families | 48 | 51 | 7 | 3 | 0 | 99/104 |

In the second group 48 calls skipped realignment, three were confirmed
and four changed. Baseline recovered 94 of 104 expected names. Both methods
reported 103 names. The four remaining misses all had the right names
on the shortlist. The correct pairs ranked 10th and 3,351st among eligible
sets in two cases and third and seventh among rejected sets in the other
two. One incorrect pair replaced another. These few changes require more
independent testing. In particular they do not establish accuracy on rare
alleles or full unselected exomes. The frozen baseline reliability table
gave Brier 0.1105 on these 55 loci versus 0.1111 for the constant training
rate. It does not apply to revised calls.

For the unchanged default path we cached immutable reference labels and
diversity, and used native-width indices for one gather at a time. In a
single local Python 3.12 process per version, we ranked A, B and C with
limit ten on the first 11 exome files in lexical order from the validation
and 60-donor HLA-B directories. Sorted JSON reports matched exactly.
First calls took 16.23 s before and 15.02 s after. Median of the next ten
fell from 0.99 s to 0.66 s. Wall times include reading local slices.
The 55-donor benchmark ran B alone. Its median warm time was 0.23 s with
the option enabled. Median warm times were 0.22 s for skipped calls and
1.34 s for rechecked calls. Extraction and downloads are separate.
These are local measurements without a cross-caller speed comparison.

### Independent long-read evidence

We repeated the original nine HiFi and 32 ONT genome rankings. With timing
removed all 41 reports matched the stored results. The additional
[Vienna ONT set](../benchmarks/hla_vienna.tsv) has 45 previously unused
families. We checked all sample and platform tags, mapped counts, build
and primary coverage. Only two donors have three independently resolved
loci. Eighty loci lack usable truth and were excluded.

| ONT locus | Exact | Expected set in top five | Expected set in first five rejected |
|---|---:|---:|---:|
| A | 11/15 | 11 | 3 |
| B | 4/6 | 4 | 2 |
| C | 24/34 | 27 | 4 |
| All | 39/55 | 42 | 9 |

The standard caller recovered 88 of 104 expected names and reported 92.
All 104 were CIWD common. Twelve of 16 misses were singleton calls. These
results informed the ONT extension rule, so this set cannot validate it.
New real rare-allele, long-read exome and long-read RNA checks remain open.

### Paired ONT and exome evidence

We fixed the singleton rules before examining new ONT predictions on
[82 donors with previously evaluated exomes](../benchmarks/hla_vienna_matched.tsv).
We scored the 177 loci with independent labels, including 34 single-name
sets. Sixty-nine loci lacked labels. Earlier WES use means these are new
libraries from known donors. Counts across the tables must not be added.

| Method | Exact / 177 | Matched / 320 expected | Names reported | Empty loci |
|---|---:|---:|---:|---:|
| ONT | 121 | 258 | 276 | 5 |
| ONT singleton extension | 130 | 267 | 285 | 5 |
| ONT with WES confirmation alone | 129 | 266 | 284 | 5 |
| WES alone | 145 | 290 | 317 | 0 |
| Earlier joint comparison | 127 | 235 | 240 | 40 |
| Updated joint comparison | 134 | 249 | 254 | 33 |

The ONT-only test added nine correct pairs and lost none. The separate
confirmation experiment required the top screened pair to contain the
singleton, gain score, add at least two reciprocal fragments and 21
weighted words, and match the WES call. It added eight correct pairs.
The joint rule requires both checks and first or tied first place on
combined scores. Seven previously withheld loci became exact. WES alone
had more exact results than joint ranking. Do not treat a low-depth ONT
genome as a stronger anchor solely because it is WGS.

This tests the combination function on known donor links. The WES and
ONT slices use different genome builds and lack independent fingerprint
markers. They cannot pass the full patient workflow. The [patient command](joint-hla.md)
still requires one build and identity checks. There is no prospective
longitudinal validation here.

### Patient checks

We tested the [DNA mixture screen](patient.md#directional-dna-mixture-screening)
on 500 synthetic trials per condition with 500 independent markers,
mean depth 40, binomial errors and one unrelated contributor. An initial
coarse error grid could mistake a uniform 2.5% error rate for a mixture.
We added a fitted background error and repeated the experiment with a
different seed. Fractions below are simulated input, not inferred purity.

| Condition | New numerical flags / 500 | Matches before | Matches after |
|---|---:|---:|---:|
| Replicate | 0 | 500 | 500 |
| Heterozygous dropout | 0 | 500 | 500 |
| 2% uniform background error | 0 | 500 | 500 |
| 1% mixture | 1 | 500 | 499 |
| 2% mixture | 70 | 500 | 430 |
| 5% mixture | 484 | 490 | 16 |
| 10% mixture | 500 | 0 | 0 |
| 20% mixture | Ineligible | 0 | 0 |

At 20% the identity model already required review and favored a relative
model. A numerical fraction would be misleading. At 5%, mean absolute
fraction error conditional on obtaining an estimate was 0.004. Low-level
mixtures often pass. Linkage, structured error and related donors were
outside this simulation.

As a separate end-to-end check, we selected 100 evenly spaced records
from 1,591 passing autosomal SNVs in a local HCC1395 tumor Mutect callset.
Normal and tumor DNA and ONT cDNA passed all three identity comparisons
on the 1,000-site panel in [patient QC](patient.md#checks-in-0225).
The normal-to-tumor screen found no clear unrelated DNA signal at 272
usable markers. The source tumor DNA supported all 100 selected variants,
as expected from ascertainment. RNA supported ten, showed trace evidence
at 16, had four low-power zero counts and lacked coverage at 70.
This checks recounting and interpretation of missing data on one specimen.
It does not test clinical sensitivity, lesion tracking or known contamination.

See the [benchmark commands and data sources](../benchmarks/README.md#selective-realignment-and-ont-comparisons).
