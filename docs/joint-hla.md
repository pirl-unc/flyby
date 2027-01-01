# Comparing HLA evidence across verified runs

Flyby can compare provisional class I candidates across visits after
[patient identity checks](patient.md). This research feature is opt-in.
It does not alter a supplied clinical genotype, make loss calls or pool
tumor expression, copy number or clonal measurements.

```sh
flyby patient --manifest patient.yaml --sites-vcf panel.vcf.gz \
    --joint-hla --as-of-day 42 -o patient-hla.json.gz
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

## Safeguards and interpretation

1. Flyby selects available runs before reading any alignment. Every included
   pair must match directly at independent autosomal sites. A conflict,
   possible mixture, relative pattern, inadequate overlap or a single run
   yields `blocked_identity` and empty loci. No HLA panel is opened. At
   least one normal DNA run is required, otherwise the result is
   `no_normal_dna`. Reported normal candidate links remain descriptive.
2. For a cleared patient, `independent` holds [rankings](hla-ranking.md)
   for every run, including technical replicates. The comparison takes at
   most one run per extraction and per specimen/assay, preferring more
   covered fingerprint sites and breaking ties by run ID. Excluded runs
   are listed. Link repeated material accurately in the manifest.
3. At each locus, select the normal WGS run with the most covered markers
   among those with ranked evidence, then fall back to normal WES.
   Marker count is a tie breaker for available input, not a measure of
   HLA coverage. Two discordant resolved normals with margins of at least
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
5. To change an anchor pair, require a different leading pair within 0.02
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
