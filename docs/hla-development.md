# Flyby HLA development plan after 0.2.25

## Scope and controls

The target is an exact, unordered two-field set at HLA-A, B and C. A single
resolved name does not establish homozygosity. A wrong but confident call
is more costly than an explicit unresolved result. Continue reporting
the unconditional exact rate, empty loci, partial calls, precision, recall,
and donors with all three sets correct. Never infer tumor loss from a blind
genotype. Keep supplied typing separate.

Use the 12 matched donors, the previously evaluated 32 exomes and the
five enriched exomes for development. They have already influenced research
decisions. Use the mapped-read slices, pinned IPD 3.65.0 references and
independent labels in the [previous report](hla-wes.md). Keep all assay
runs and documented relatives together. Create fresh calibration and
evaluation partitions before evaluating new scoring. Freeze code and
thresholds before scoring independent labels. Record gains and regressions
per locus, by donor and by assay. Count failures and abstentions in the
denominator. Compare cold and warm runtime on the same hardware.

## 1. Diagnose and rank HLA-B alternatives

Replay the six exposed errors. The expected names survived shortlisting
in every case, four lost on rank and two failed support checks. Inspect
evidence for the best template per distinct pair before filters, the
increment over a singleton, and the support attributed exclusively to
each partner. Retain competing synonymous templates through scoring.

Test improvements on the captured sequence. Compare the fragments
explained by each competing pair, including the weaker partner. Avoid
rewarding reference flanks that were never observed. Test recovery of
pairs rejected for weak support against known singleton sets, sparse
loci and the other two genes. Bound extra work by using existing bitset
and matrix operations. Keep the old scorer as a comparator. Promote an
experiment only if independent exact HLA-B improves without an offsetting
loss across A/C or a collapse in call rate. Otherwise keep it experimental
and publish what failed.

## 2. Expose alternatives and measure uncertainty

Return distinct two-field alternatives, gaps, best single-template
evidence, support and eligibility. A tied top score must remain ambiguous.
Show an explicit limited-evidence state for a fallback. Preserve the
existing return type for existing callers. Bound the displayed list and
state when it truncates. Measure how often the expected set is among the
top choices and how often it was filtered out.

Fit confidence on separate donors, using only features observable during a
blind call. Use coarse, auditable estimates with sample counts. Keep
calibration tied to the specific caller, reference and assay. Avoid
extrapolating calibrated WES confidence to RNA, long reads or a patient
consensus. Evaluate calibration against a constant-rate baseline with
Brier score, reliability and accuracy versus fraction retained. Withhold
unsupported estimates or high-confidence claims. No self-training on
evaluation labels.

## 3. Combine verified runs conservatively

Use the [patient manifest](patient.md). Apply the same availability cutoff
to fingerprints and HLA calls. Require a direct compatible identity result
for every participating pair. Block conflicting, insufficient or mixed
evidence. Deduplicate technical material, anchor on normal DNA, and retain
each specimen's observations. Generate alternatives independently even
where another assay already made a call. Compare shared hypotheses across
assays, with bounded contributions from related measurements. Flag weak
or contradictory evidence and show exactly what changed relative to the
anchor. Never turn missing RNA into evidence of inherited absence.

Compare the experimental method with a normal-only call and simple
agreement of two assays on the matched development set. Test swapped
samples, repeated libraries, a missing second allele, unequal expression,
multiple normals and later visits. Label these checks separately from
prospective longitudinal validation. Keep joint calls opt-in.

## 4. Expand validation in parallel

Inventory indexed, publicly available PacBio HiFi and ONT alignments and
independent labels, intersect by donor, then remove previously used
families. Fetch only the required intervals when possible. Check reference
build, primary alignments, index counts and sample identifiers. Report
real data by platform and assay. Count shared donors once per comparison.
Keep simulations, assemblies and actual read calls separate.

Measure the particular alleles outside a pinned common catalog in addition
to all loci in those donors. Report the catalog definition and denominator.
A catalog category does not establish a numerical frequency. Leave
unsupported platform and rare-allele claims open. Save reproducible
commands and aggregate results without individual read or fingerprint data.

## Delivery

Each PR includes a version bump. Run focused tests, lint, the full suite,
the example and wheel checks. Record benchmark limitations, verification
and any follow-up experiments. Release tags follow successful merged PRs.
