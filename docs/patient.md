# Cross-sample identity screening

Use `flyby patient` to check that a collection of indexed BAM or CRAM files is
consistent with a shared genetic source. A single manifest can describe
several normals, lesions, assays and visits. The command compares each pair
directly. By default, the report covers identity checks only. Add
[`--joint-hla`](joint-hla.md) to compare provisional class I calls after all
pairs match. This includes sensitive HLA names in the output. The existing
single-specimen commands run independently.

## Run a comparison

Install the BAM extra and adapt the [short example](../examples/case.yaml).
Use pseudonymous identifiers. Reports retain those identifiers, tissue and
visit metadata. Keep reports and alignments under appropriate access controls.

```sh
flyby patient --manifest patient.yaml --sites-vcf panel.vcf.gz \
    --reference-filename genome.fa --max-sites 1000 --as-of-day 42 -o qc.json.gz
```

```python
from flyby import profile_patient

report = profile_patient("patient.yaml", "panel.vcf.gz", as_of_day=42)
if report["review_required"]:
    for pair in report["pairs"]:
        if pair["status"] != "match":
            print(pair["left"], pair["right"], pair["status"], pair["flags"])
```

The CLI uses up to eight parallel readers for large marker panels. Each
reader opens its own indexed alignment. Use `--workers 1` for serial I/O
or reduce the count on shared storage. The Python API defaults to one
reader. For parallel scans call `profile_patient(..., workers=4)` from a
script guarded by `if __name__ == "__main__":`. No fingerprint files are
written by default. Additional visits reuse each library’s genotype likelihoods
within a run of the command.

A zero exit code means a report was produced. Read `review_required` before
using it. It is true with fewer than two runs or when any comparison lacks
a match. One pair can conflict even if both runs agree with a third.
Comparisons are correlated. A second sequencing run of the same library is
especially weak evidence for independent verification.

## Compare tumor measurements

With `--track-somatic`, add any of these fields to a run. A result becomes
available with its alignment unless its own reporting day is supplied.

| Run | Input | Optional date |
|---|---|---|
| Tumor DNA | `purity` | `purity_available_day` |
| Tumor DNA | `cn_segments` | `cn_available_day` |
| Tumor DNA | `sv_vcf` | `sv_available_day` |
| Tumor DNA | `somatic_vcf` | `somatic_available_day` |
| Tumor RNA or scRNA | `expression_tpm` | `expression_available_day` |

Supply nonoverlapping 1-based inclusive segment TSVs with `chrom`, `start`,
`end`, `cn_major` and `cn_minor`, as written by Flyby. For autosomal
segments, one mutant copy present in all tumor cells has expected fraction
`p / (2(1 − p) + p × total_CN)` at purity `p`. For supported, normal-screened
SNVs, `ccf_by_multiplicity` gives estimates for major-copy and single-copy
multiplicity. Values above one flag incompatible assumptions or sampling
noise. The range describes multiplicity uncertainty only.

For a one-sided SNV, Flyby projects a conservative lower estimate of
the positive tumor cell fraction onto one copy in the other specimen.
A missing segment in a supplied table, complete deletion, subclonal
segment or unknown target purity with CN inputs makes the comparison
inconclusive. A run without a segment table retains the diploid assumption.
The affected markers appear in `purity_limited_markers`.

`somatic.visit_comparisons` groups comparisons by specimen in collection
order, even without SNVs. It reports base pairs with changed total or
allele-specific copy number across jointly measured clonal autosomes,
exact shared SV types and breakpoint coordinates, and the ten largest
changes in log2(TPM + 1) among common genes within each RNA assay.
Supply preselected somatic SVs and comparable gene TPM tables. Breakpoint
orientation, gene expression changes due to cell composition and subclone
ancestry remain unresolved. Different libraries stay separate.

## Reuse verified evidence

For repeated analyses add `--evidence-cache PRIVATE_DIR`. Use a private
local directory per patient. Its contents include sensitive marker counts,
HLA rankings and fragment signatures. Keep it separate from shared
`--hla-cache` reference indexes. The cache is unencrypted. Restrict access
and remove it when the case is complete.

Flyby checks file identity, size and modification times of alignments,
indexes and local CRAM references. It keys fingerprints by the selected
panel and HLA by the reference digest and ranking settings. It recounts
new somatic markers even in old libraries. It reruns identity checks and
joint scoring on every invocation. Use a fresh directory if storage does
not reliably record changes or if external CRAM sources change.

With `--verified-subset`, a library with only insufficient comparisons can
sit out joint HLA and somatic tracking. All other libraries must match
each other directly. A conflict, mixture signal, other review flag or
incomplete overlap among the remaining libraries still blocks integration.
The full report keeps `review_required` true and lists the included and
excluded run IDs under `verified_subset`. Single-library analyses remain
available via `run` or `rank-hla`.

For greater sensitivity to small DNA mixtures, try `--max-sites 6000`
with a large, well-covered panel. This costs more on the first scan.
`trace_mixture` triggers review without estimating a fraction. It requires a
log10 likelihood gain of at least 1.5, a frequency trend score of at least
3 and recurrent discordance on three chromosomes. The score tests whether
discordant reads concentrate at markers where an unrelated donor is more
likely to carry the discordant allele. Mapping bias can also produce a trend.

At mean depth 40, 500 independent simulated panel markers flagged
32/500 one-percent and 169/500 two-percent mixtures including traces,
with two trace flags in 1,500 controls. At 6,000 markers the corresponding
counts were 139/150 and 150/150 with no flags in 450 controls. The default
1,000 markers flagged 54/300 and 209/300 with one trace in 900 controls.
These simulations use independent sites and uniform errors. They cannot
exclude contamination in real samples. Reproduce with
`python -m benchmarks.mixtures --sites 6000 --depth 40 --seed 519372 --repeats 150`.

## One entry per specimen

Use this form for a single visit or a series of biopsies. Each sample has
a unique ID, role, collection day (default 0) and list of runs. Give every
run a unique ID across the entire case. Paths are relative to the YAML.

```yaml
patient_id: P01
build: GRCh38
samples:
  - id: blood
    role: normal
    runs:
      - {id: n, assay: WGS, platform: ILMN, path: blood.bam}
  - id: biopsy
    role: tumor
    day: 12
    runs:
      - {id: t, assay: WES, platform: ILMN, path: tumor.bam}
      - {id: r, assay: RNA, platform: ONT, path: transcripts.bam}
```

Add another specimen for a new lesion or collection day. Use `source` and
`lesion` to link the same tissue or lesion over time. Put `available_day`
on runs reported later. `--as-of-day` excludes future results. Supply a
common `reference_filename` next to `build` for CRAM or override it on
individual runs. Use the [detailed form](../examples/patient.yaml) for
explicit visits, aliquots, technical repeats and normal candidates.

| Assay | Identity and somatic counts | HLA evidence |
|---|---|---|
| WES, WGS | DNA reads | Genomic panel. Normal DNA anchors inherited calls. |
| RNA | Transcript reads | Coding panel, allowing expression imbalance. |
| scRNA | One vote per corrected cell barcode and UMI at each site | One primary alignment per cell and UMI per locus. |

Use `ILMN` or `Illumina`, `ONT` or `Nanopore`, and `PacBio-HiFi` or
`CCS`. Plain `PacBio`, `PacBio-Kinnex` and unrecognized manifest platforms
use the generic error model. Platform names describe the input. Validation
coverage varies across assays and platforms.

Both RNA assays are excluded from DNA mixture estimates and DNA-only
tumor comparisons. For scRNA, provide corrected `CB` and `UB` tags.
Untagged reads are skipped. A molecule needs a strict majority of observations
for a marker vote. At HLA loci Flyby selects the longest aligned read,
breaking ties by mapping quality, read name and sequence. Inspect
`molecule_counts` for input, tagged and retained totals. These exploratory
pseudobulk counts combine cells within a run. Use `flyby cells` for clusters.

For shared HLA, Flyby retains at most one run per specimen and assay
unless distinct technologies have distinct declared `extraction` IDs.
Reuse an extraction ID for dependent measurements. Technical repeats
remain visible in the independent results. RNA and scRNA share a single
weight budget across visits. Additional expression libraries cannot
replace the required normal DNA.

## Detailed patient YAML

- Set `schema` to `flyby-patient-v1` and supply one `patient_id`. Use unique,
  nonempty string IDs in each collection. Quote numeric IDs in YAML.
- Each visit has an `id` and integer `day` on a common timeline. A specimen
  links to a visit through `visit`, has role `normal` or `tumor` and may have
  a `source` and `lesion`. Multiple lesions can have the same visit. Use a
  new specimen ID for a later biopsy of a known lesion.
- Give each run an `id`, `specimen`, `aliquot`, `extraction`, `library`,
  `assay` (WGS, WES, RNA or scRNA), `platform`, `build` (GRCh37 or GRCh38) and
  `path`. Supply `capture` for a known kit. Reuse material IDs for technical
  replicates. An aliquot belongs to one specimen, an extraction to one
  aliquot and a library to one extraction, assay and capture design.
  The report indicates the closest shared material between two runs.
  Reusing a file or hard link triggers an error. Copies of a file at new
  paths require manual review.
- Alignment paths and run-specific `reference_filename` paths are relative
  to the manifest. A run reference overrides the command-line default.
  All included runs must share a genome build. Flyby checks recognized
  chromosome 1 lengths where present and rejects multiple read-group sample
  names within a file. Verify reference and strand consistency yourself.
- Set `available_day` when a run became available later than the specimen
  collection day. The default is the visit day. The inclusive `--as-of-day`
  filter validates manifest structure but skips reading future files and
  omits them from the output. It cannot reconstruct changes to historical
  alignments or metadata. Preserve the original inputs.
- Optional `normal_candidates` declare links between tumors and normals for
  inherited genotype and paired depth analyses. The report echoes the
  declared links within the selected time window. A genetic match alone
  cannot establish capture, assay or depth compatibility.

## Panel and interpretation

Use a small, build-matched, forward-strand VCF of common SNPs ascertained
independently of the patient. Expressed exonic markers help with RNA.
Flyby uses the ALT frequency in INFO/AF and ignores sample genotypes.
It keeps passing biallelic SNVs with AF from 0.2 through 0.8 on autosomes
other than chromosome 6. It spaces sites by at least 250 kb, then samples
up to the requested limit deterministically. The report gives a digest of
the selected markers and frequencies. These are **marker frequencies for
identity screening**. They supply neither HLA prevalence nor patient ancestry.

Each marker is measured once per run. Flyby counts reference and alternate bases at mapping
and base quality 20 or higher. Other bases are ignored. Pair comparisons
use sites with at least eight observations on each side. The report gives
the shared site count, chromosome count, count of opposite sites (absolute
allele fraction difference at least 0.90), and log10 likelihood ratios for
a shared genotype against unrelated, parent–child and full-sibling models.
Only summary statistics leave the pileup comparison.

The model uses Hardy–Weinberg genotype weights and allows one or two
alleles to be shared by descent. A binomial mixture downweights deep
pileups by capping effective depth at 40, allows allelic imbalance and
adds a dropout component for tumors and RNA. Scores are exploratory.
Marker correlations, population structure, sample mixtures, copy-number
changes and mapping artifacts can distort them. They have no calibrated
interpretation as probabilities of identity or kinship.

| Pair status | Interpretation |
|---|---|
| `match` | At least 100 shared sites, a log10 ratio of at least 6 against unrelated and at least 2 against both relative models, with no contradictory flags. |
| `conflict` | Evidence against a shared source. The unrelated model wins by at least 6 log10 units or at least three opposite sites exceed 5% of the overlap, unless a relative model triggers review. |
| `review` | A relative model beats both shared and unrelated by at least 2 log10 units, or a potential mixture pattern prevents clearance. The flags describe model evidence. See the directional DNA screen below for the subset eligible for a mixture estimate. |
| `insufficient` | Too little overlap, low genotype diversity or no decisive evidence. A conflict can still be detected at 50–99 sites. |

Below 50 sites, below four chromosomes or with fewer than three sites in
each allele fraction range (at most 0.2, intermediate, at least 0.8) in
either run, Flyby withholds the ratios. A repeated minor allele signal is
flagged at sites with 20 or more reads in both runs and at most 2% minor
observations in one. At least 10 such sites are required. At least three
and at least 10% must show three or more discordant observations at 8–25%
in the other run. Tumor biology can also produce this pattern.

Identity screening cannot detect same-donor lesion swaps or distinguish
identical twins. Transplant chimerism can yield a real mismatch. A match
cannot rule out low-level contamination. Review disagreements with
independent evidence before attributing them to a sample swap.

## Checks in 0.2.25

We intentionally combined two reference cell-line donors in one manifest
as a negative control. We used 1,000 markers selected from the
[Somalier GRCh38 RNA VCF](https://github.com/brentp/somalier/files/4566475/sites.hg38.rna.vcf.gz)
with compressed file SHA-256
`901cb1c396460a94a69b21f7f20e51fd2d74ed33ee0857343784bc123f4aa0fa`.
The selected panel digest was
`8f2f85a435b4b327dc6d6a39c17c088613b9d1f271ca8881f57cde2a4e7b1363`.
Each donor contributed normal and tumor Illumina DNA and one RNA library.

| Comparison | Pairs | Shared sites | Opposite sites | Result |
|---|---:|---:|---:|---|
| COLO829, including RNA [SRR8615617](https://www.ncbi.nlm.nih.gov/sra/SRR8615617) | 3 | 263–356 | 0 | 3 matches |
| HCC1395, including ONT cDNA [SRR23456710](https://www.ncbi.nlm.nih.gov/sra/SRR23456710) | 3 | 116–484 | 0 | 3 matches |
| Cross-donor | 9 | 88–354 | 17–85 | 9 conflicts |

These 15 comparisons reuse six libraries from two donors. They check
end-to-end behavior, including CRAM decoding and sparse RNA overlap.
They cannot estimate a population error rate or validate a longitudinal
cohort, and the real-data check omits WES and PacBio.

We also ran a [count simulation](../benchmarks/patient_qc.py) to isolate
the decision rules. In the development simulations an earlier rule cleared
two of 1,000 simulated 20% mixtures at 50 markers. We therefore required
at least 100 shared markers for a match. To reproduce checks with a
separate seed, run these commands from the checkout.

```sh
for n in 50 100 200; do
    python -m benchmarks.patient_qc --sites "$n" --seed 17366 --repeats 1000
done
```

At 100 and 200 generated sites, all 1,000 replicate and all 1,000
dropout pairs per size matched. Zero unrelated, parent, sibling, low-depth
or 20% mixture pairs matched at either size. All low-depth pairs were
insufficient. At 50 sites every replicate was insufficient by design.
The simulation uses independently sampled genotypes, binomial counts,
Poisson depth and simplified dropout. It does not simulate alignment,
ancestry structure, linkage or realistic tumor copy-number segments.
These controlled checks do not measure clinical sensitivity or specificity.

## Directional DNA mixture screening

Each pair now includes `mixtures`. An empty list means no eligible direction.
A separate normal DNA run anchors each estimate. An eligible normal pair
can have two directions. RNA, shared aliquots, extractions or libraries,
conflicts, suspected relatives and insufficient identity evidence are
excluded. The numerical screen can still run when the earlier minor-allele
excess flag alone requires review. It can put a pair into review and can
never clear a flagged pair.

For each direction, require depth at least 20 on both sides, at most
2% minor observations in the anchor, at least 50 usable sites on at least
four chromosomes and five or more each with REF and ALT majorities in the
anchor. Model the target discordant counts as a mixture with one unrelated
contributor. At a REF anchor use the panel ALT frequency, and at an ALT
anchor use its complement. Average over zero, one and two discordant
copies with Hardy–Weinberg weights. For fraction f, dosage g and error e
the expected discordant fraction is e + (1 − 2e)fg/2. Cap effective depth
at 100 and add a 1% flat outlier component. Profile a background error
grid and a separately fitted constant error against mixture fractions from
0 through 30% at one percentage point intervals.

A log10 likelihood gain of at least 3 over the fitted zero-mixture model
and recurrent evidence on at least three chromosomes trigger
`dna_mixture_signal`. Recurrence requires three or more discordant reads at
up to 40% of depth. `possible_mixture` gives the best grid fraction and the
range within a factor of ten of the best likelihood. This is a model
support range without calibrated coverage. `at_upper_limit` flags a
boundary fit and withholds the fraction. `no_clear_signal` and
`insufficient` also give null fractions. None establishes a clean library.
Biased capture, mapping errors, a mixed anchor, related contributors and
different allele frequencies can mislead the model. Tumor material from
the same person requires separate evidence.

## Track supplied tumor SNVs across visits

Add fields like these to an existing tumor DNA run in the
[manifest](../examples/patient.yaml). A date later than the alignment
availability keeps future marker discovery out of earlier comparisons.

```yaml
somatic_vcf: example/R02.somatic.vcf.gz
somatic_available_day: 12
```

```sh
flyby patient --manifest patient.yaml --sites-vcf panel.vcf.gz \
    --track-somatic --as-of-day 42 -o tracked.json.gz
```

Python accepts `track_somatic=True`. After identity checks, Flyby reads
available VCFs relative to the manifest. Supply preselected tumor markers
on the same build. Only PASS or unfiltered biallelic A/C/G/T SNVs on
autosomes and X enter the union. Genotype columns are ignored. A conflicting
REF at the same position is an error. Verify the assembly yourself.
Each distinct marker is recounted in every included alignment, including
RNA and normals. Large marker sets can be slow on CRAM. The report
contains sensitive coordinates and counts. Use appropriate access controls.

- `somatic.status` is `blocked_identity`, `no_markers` or `observed`.
  A blocked analysis never opens the marker files.
- `markers` gives declaring run IDs and per-run reference-plus-alternate
  depth, ALT count and fraction. At least three ALT reads at depth 15
  or greater are `supported`. Other positive counts are `trace`. Absent
  coverage gives `uncovered` and a null fraction. Zero ALT counts at depth
  1–58 give `low_power`. At depth 59 or above they give `zero_below_5pct`
  because the chance of zero successes under independent 5% sampling is
  below 0.05. This bound depends on unbiased independent observations.
- `tumor_dna_pairs` compares runs from different tumor specimens. It
  requires measured normal DNA at depth 15 or more, no measured normal
  at 10% ALT or higher and fewer than two ALT reads in every normal DNA
  library. `left_only` and `right_only` require support on one side and
  a well-covered zero on the other. If the other side has weak signal
  or inadequate coverage, see `inconclusive_other`. Inspect specimen IDs
  and visit days for chronology. Left and right follow manifest order.
- `normal_checks` applies the existing paired-sample screen separately to
  each tumor and normal DNA run. Trace signal and the normal-to-tumor
  signal ratio can prompt review for carryover. The ratio depends on
  allele balance, purity and coverage. It cannot identify the source of
  carryover or measure an unrelated donor fraction.

Repeated assays remain separate observations. RNA silence, insufficient
coverage, purity differences and copy-number changes can all affect apparent
disagreement. These summaries do not establish mutation loss or assign
lesion identity. See the [checks and limitations](evidence-cycle.md#patient-checks).

### Compare samples with different purities

If you have an independent purity estimate, add `purity: 0.08` to the
corresponding **tumor DNA run**. Give a fraction in (0, 1]. Leave it out
when unknown. See [two example visits](../examples/case.yaml).

Suppose a marker has 40 ALT reads out of 100 in an 80% pure biopsy. A
second biopsy at 2% purity has 100 reads and no ALT. Even a mutation in
every tumor cell could give zero reads at that depth. Flyby keeps the
observed zero and counts this comparison in `inconclusive_other`.
`purity_limited_markers` lists the affected marker IDs. At depth 2,000
the same zero clears the sensitivity check.

The check only restricts one-sided observations that passed the normal
and 5% depth checks. It applies when the run with zero reads supporting
the variant has a supplied purity. Flyby takes the lower end of a 95%
Wilson interval on the positive run's allele fraction, divides by that
run's purity (1 when unknown), caps at 0.5 and multiplies by the other
run's purity. The one-sided 95% upper bound for the zero must be at or
below that projection. The diploid model applies to autosomes. X markers
are inconclusive under this check. Without segment inputs the original 5% rule still applies
when the zero run lacks a purity estimate.

This is a sensitivity check under unchanged tumor cell fraction with
one mutant copy and independent sampling. Copy number, biased mapping,
uncertain purity or subclones can violate these assumptions. A one-sided
observation cannot establish mutation loss. The summary displays up to
eight pairs by report library number, with the earlier day first within
each pair. JSON retains all pairs in manifest order.
