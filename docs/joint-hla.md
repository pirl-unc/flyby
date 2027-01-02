# Comparing HLA evidence across verified runs

Flyby can compare provisional class I candidates across visits after
[patient identity checks](patient.md). This research feature is opt-in.
It does not alter a supplied clinical genotype, make loss calls or pool
tumor expression, copy number or clonal measurements.

```sh
flyby patient --manifest patient.yaml --sites-vcf panel.vcf.gz \
    --joint-hla --as-of-day 42 --hla-cache "$HOME/.cache/flyby/hla" -o patient-hla.json.gz
```

```python
from flyby import profile_patient

report = profile_patient("patient.yaml", "panel.vcf.gz", joint_hla=True, as_of_day=42)
hla = report["joint_hla"]
print(hla["status"])
for gene, decision in hla["loci"].items():
    print(gene, decision["status"], decision["calls"])
```

Use the [example manifest](../examples/patient.yaml) with real indexed BAMs
or CRAMs. Run-specific reference paths override the CRAM default. Local
`--genomic-hla-fasta` and `--coding-hla-fasta` override the default IPD
panels for DNA and RNA respectively. All patient runs must be on one build.
Store the report like genotype data. It contains HLA names, per-run
alternatives, and specimen and visit identifiers.

Bare `--joint-hla` and `joint_hla=True` use the consensus procedure below.
[Shared fragment scoring](shared-hla.md) uses the same identity checks and
normal conflict veto. It also accepts [independent technologies and
single-cell RNA](patient.md#one-entry-per-specimen). Select it with
`--joint-hla shared` or `joint_hla="shared"` to compare both methods.

## Safeguards and interpretation

1. Flyby selects available runs before reading any alignment. By default, every included
   pair must match directly at independent autosomal sites. A conflict,
   possible mixture, relative pattern, inadequate overlap or a single run
   yields `blocked_identity` and empty loci. No HLA panel is opened. At
   least one normal DNA run is required, otherwise the result is
   `no_normal_dna`. Reported normal candidate links remain descriptive.
2. For a cleared patient, `independent` holds [rankings](hla-ranking.md)
   for every run, including technical replicates. The comparison takes at
   most one run per extraction and per specimen/assay, preferring more
   covered fingerprint sites and breaking ties by run ID. Normal WGS
   may retain one run per recognized technology (Illumina, HiFi, ONT)
   from separate extractions. An unknown platform cannot be counted
   alongside another WGS run from the same specimen. Excluded runs
   are listed. Link repeated material accurately in the manifest.
3. At each locus, prefer ranked normal WGS, then normal WES. Within an
   assay, prefer greater fragment support for the best singleton at that
   locus, then more covered markers and lexicographically earlier run ID.
   Two discordant resolved normals with margins of at least
   0.01 and no aggregate evidence ties yield `normal_conflict`. A missing
   ranked normal yields `no_normal_evidence`.
4. Compare the union of up to 15 eligible sets per run. Within each run,
   support declines linearly from 1 at the best score to 0 at a gap of
   0.03. Only the anchor uses the reference-adjusted score. Other runs use
   the read and word component. A set outside a run's shortlist contributes
   zero support from that run. The anchor has weight 1. Other normals share
   1, tumor DNA shares 0.6 and all RNA shares 0.4. The five leading sets
   show contributions and which runs independently led with that pair.
   These are heuristic scores. They have no calibrated probability scale.
5. For the weighted score alone to change an anchor pair, require a different leading pair within 0.02
   of the anchor's top score and at least two additional representative
   runs leading with that pair. A tied anchor needs one corroborating
   pair within the same margin. To extend a singleton, retain its name,
   require two other distinct assays leading with the proposed pair and
   require a close normal alternative or a screened normal pair with
   reciprocal gain of at least three. Strong normal conflicts veto changes.
   Missing RNA or a tumor singleton cannot remove a normal allele.
   In 0.2.29 one additional rule can resolve a tied comparison. For an
   ONT normal WGS singleton, the [ONT extension](hla-ranking.md#recheck-uncertain-calls)
   must pass, the same pair must lead in normal Illumina WES from another
   extraction, and no ranked representative may call a name outside it.
   The pair must also share or win first place in the combined scores.
   Read `basis: ont_wes_extension`, `screened_anchor` and `confirming_normals`
   on these refinements. They stay in `review_loci` even when refined.
   See [paired ONT and exome evidence](evidence-cycle.md#paired-ont-and-exome-evidence).
6. An unresolved joint tie or a proposed change without enough evidence yields
   `unresolved` and empty joint calls. Read `normal_calls` separately.
   `normal_only` and `single` retain provisional normal evidence. A
   `corroborated` pair agrees with another independent run. A `refined`
   result gives a different pair from the original normal answer.
   `review_loci` lists loci without corroboration or refinement.
   `leave_one_out` recomputes each decision without one representative
   at a time, without promoting excluded technical replicates.

The same cut-off applied to a frozen manifest can reconstruct evidence
available at a visit. Each invocation recomputes the comparisons. There is
no persistent incremental genotype store. The scoring model does not fit
purity, allele-specific expression or loss directly, and does not estimate
population ancestry. A shared genetic origin cannot detect an exchange of
lesions collected from the same person.

## Comparing independent libraries in 0.2.30

The strong normal conflict veto precedes every refinement. Otherwise
Flyby can use the following additional sources of support before falling
back to the weighted score. The original independent rankings and score
contributions stay visible even when a separate check decides the call.

- With `--realign` and `flyby[realign]`, [selective realignment](hla-ranking.md#recheck-uncertain-calls)
  checks short-read normal DNA only. A revised pair must be confirmed by
  another normal pair or a matching independent normal revision. All
  ranked libraries' called names must fit that pair after those revisions.
  See `confirmed_realignment`, `realigned_normals` and `confirming_normals`.
  Any revision stays under review even if it fails confirmation.
- `normal_majority` requires at least two independent normal DNA pairs
  to agree and a strict majority of ranked normal DNA. A majority cannot
  override a contradictory strong normal pair.
- `partial_normal_match` retains a normal pair when independent normal
  singletons are compatible. At least one supporting pair must have
  reciprocal gain of at least three fragments and 21 weighted words.
  Its reciprocal fragment gain must exceed the entire best singleton
  support in each partial run. No ranked run may be tied or call an
  outside name. These decisions stay under review. `partial_normals`
  identifies the runs that observed only one of the two alleles.

Read `differing_loci` alongside `review_loci`. For every input, including
excluded replicates, `run_comparisons` compares the independent baseline
with the provisional joint call. It reports `same_set`, `partial` (a subset),
`additional` (a superset), or `discordant`, with the names unique to each.
Ambiguous or sparse calls give `unresolved`. If the joint comparison
withholds the genotype, the status is `no_joint_call`. These differences
alone cannot identify allele loss, silencing, contamination or sequencing
error. See [the matched DNA evaluation](multimodal-hla.md).

## Development checks

We used the 12 previously exposed donors to compare the combination rule
with single assays and exact agreement of any two. Calls were generated
independently from matched WGS, WES and RNA. Their HLA-only slices lack
fingerprint sites and mix reference builds, so this tests the combination
function in isolation using known donor links. It is not a patient CLI
validation or a prospective estimate. Every set is compared with separate
two-field labels. Matching a singleton does not establish homozygosity.

| Method | Exact sets | Correct / expected | Correct / reported | Complete donors |
|---|---:|---:|---:|---:|
| WGS | 28/36 | 56/64 | 56/61 | 6/12 |
| WES | 29/36 | 59/64 | 59/66 | 6/12 |
| RNA | 30/36 | 60/64 | 60/66 | 8/12 |
| Two assays agree | 31/36 | 61/64 | 61/66 | 8/12 |
| Joint ranking | 31/36 | 61/64 | 61/66 | 8/12 |

Four WGS sets changed. Three changes corrected the set and none lost
an exact set. Five incorrect sets remained. The joint rule did not
outperform simple agreement on this development set.

In a separate end-to-end COLO829 run, normal WES, tumor WES and tumor RNA
passed all three fingerprint comparisons. HLA-B and C were corroborated.
Normal WES alone proposed a second HLA-A name. The joint result withheld
A while preserving the disagreement and the original normal call. This
does not confirm allele loss. See [reproduction and stress tests](../benchmarks/README.md#joint-hla-checks).

As a negative control, adding the three HCC1395 runs from the [QC
check](patient.md#checks-in-0225) produced six matches and nine cross-donor
conflicts. The patient command returned `blocked_identity` with no joint
loci and no independent HLA reports.
