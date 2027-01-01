# Cross-sample identity screening

Use `flyby patient` to check that a collection of indexed BAM or CRAM files is
consistent with a shared genetic source. A single manifest can describe
several normals, lesions, assays and visits. The command compares each pair
directly. By default, the report covers identity checks only. Add
[`--joint-hla`](joint-hla.md) to compare provisional class I calls after all
pairs match. This includes sensitive HLA names in the output. The existing
single-specimen commands run independently.

## Run a comparison

Install the BAM extra and adapt the [example manifest](../examples/patient.yaml).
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

A zero exit code means a report was produced. Read `review_required` before
using it. It is true with fewer than two runs or when any comparison lacks
a match. One pair can conflict even if both runs agree with a third.
Comparisons are correlated. A second sequencing run of the same library is
especially weak evidence for independent verification.

## Patient YAML

- Set `schema` to `flyby-patient-v1` and supply one `patient_id`. Use unique,
  nonempty string IDs in each collection. Quote numeric IDs in YAML.
- Each visit has an `id` and integer `day` on a common timeline. A specimen
  links to a visit through `visit`, has role `normal` or `tumor` and may have
  a `source` and `lesion`. Multiple lesions can have the same visit. Use a
  new specimen ID for a later biopsy of a known lesion.
- Give each run an `id`, `specimen`, `aliquot`, `extraction`, `library`,
  `assay` (WGS, WES or RNA), `platform`, `build` (GRCh37 or GRCh38) and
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

One pileup pass per run counts reference and alternate bases at mapping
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
| `review` | A relative model beats both shared and unrelated by at least 2 log10 units, or a potential mixture pattern prevents clearance. The flags describe model evidence. They cannot establish a family relationship or contamination fraction. |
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
