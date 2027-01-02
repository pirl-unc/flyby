# Flyby

Profile one tumor or compare DNA and RNA across specimens, lesions and visits.
Flyby accepts partial inputs on GRCh37 or GRCh38. It is exploratory research
software and cannot establish a diagnosis or treatment eligibility.

## Start with one specimen

Install [Flyby](https://pypi.org/project/flyby/) with `pip install 'flyby[bam]'`
for a published release. To try this checkout and its included example,
use Python 3.11 or newer.

```sh
python -m pip install -e '.[bam]'
flyby run --somatic-vcf examples/somatic.vcf --expression-tpm examples/expression.tsv \
  --summary -o results
```

Open **`results/summary.md`** first. Use a fresh output directory for each run.
You can begin with just a VCF or a gene TPM table. Add measurements as they
arrive. See [input combinations](docs/workflows.md#choose-inputs) for
copy number, purity, clonality, structural variants and single-cell data.

## Compare libraries or visits

Adapt [case.yaml](examples/case.yaml) and supply a build-matched common SNP
panel with INFO/AF. Each specimen has its own role, day and sequencing runs.

```sh
flyby patient --manifest case.yaml --sites-vcf panel.vcf.gz \
  --joint-hla shared --track-somatic --summary -o patient.json.gz
```

Every pair contributing to an analysis must pass identity checks.
Check `review_required` and any mixture signals first. Shared HLA needs
normal DNA. Somatic tracking recounts declared tumor markers in each run.
Add a [known purity](docs/patient.md#compare-samples-with-different-purities)
to each tumor DNA run to check whether dilution could explain zero ALT
reads. Use `--as-of-day 42` to see only results available by day 42.
For repeated visits, use `--evidence-cache PRIVATE_DIR` to reuse measurements.
`--verified-subset` can set aside isolated libraries with insufficient overlap.
[Patient inputs, copy number, SVs and expression](docs/patient.md)

## Inspect one HLA library

```sh
flyby rank-hla --bam normal.bam --assay wes --platform ILMN --summary -o hla.json
```

Use WES, WGS, RNA or scRNA with Illumina, ONT or PacBio alignments. Specify
HiFi when applicable. scRNA requires corrected CB and UB tags. HLA calls are
provisional. A single reported name leaves the second copy unresolved.
[Review criteria and validation](docs/hla-reliability.md)

## Find a setting

Run `flyby` for the command list, `flyby run --help` for common inputs and
`flyby run --help-all` for all settings. Progress goes to terminal stderr.
Use `--progress` in logs or `--no-progress` to disable it. Omit `--summary`
for structured output. HLA reference downloads can be avoided by supplying
local FASTA files.

- [Installation extras and Python examples](docs/workflows.md)
- [Input formats and output tables](docs/io.md)
- [CLI and API reference](docs/reference.md)
- [Single-library HLA](docs/hla-ranking.md) and [shared HLA](docs/shared-hla.md)
- [Benchmarks and known errors](docs/benchmarks.md)
- [Development and release checks](RELEASING.md)
