# Regression checks for the Flyby audit

The original reports describe the 0.2.0 working tree. Most corrections shipped in 0.2.1 via [PR 29](https://github.com/pirl-unc/flyby/pull/29). [PR 30](https://github.com/pirl-unc/flyby/pull/30) extends the fixes and verification. The checks below describe the combined tree. From the repository root, run `./test.sh` or select a file such as `./test.sh tests/test_regressions.py`.

| Issue | Behavior to verify | Tests or supporting files |
|---|---|---|
| 2 | Paired low-VAF, indel, SV and reviewed cell signals survive QC. FFPE warnings require evidence. Purity QC follows the observed sample. | test_regressions, test_evidence |
| 3 | Partial bounds, older allele statuses and sample-specific cluster summaries render. | test_regressions |
| 4 | DNA and spliced references differ. Locus counting, ALT contigs and barcode batches preserve assignments. Synonymous or normal-supported alleles remain assessable. | test_reads_cells, test_regressions, test_hla_and_sv |
| 5 | Reference clusters retain comparisons. Sparse, TSV, H5AD and cell allele evidence paths handle missingness and molecule tags. | test_reads_cells, test_regressions |
| 6 | Normalized alleles and minimized multiallelic effects retain paired depth and ALT counts. | test_regressions, test_evidence |
| 7 | PR/SR and normal support, both breakends, sex-aware dosage, long spans and annotated exports are retained. | test_regressions, test_hla_and_sv |
| 8 | RNA markers, TPM loaders, measured genes and optional-model provenance have dedicated tests. | test_rna_workflow, test_references |
| 9 | Resolved purity, RNA sample, backend and warnings reach their consumers. Reusing screens preserves observations and refits changed RNA settings. | test_pipeline_and_cli, test_rna_workflow, test_references |
| 10 | Sparse mismapped Y reads cannot override a diploid X profile. | test_cn, test_regressions |
| 11 | Likelihood and exclusion bound multiplicity by major CN. | test_regressions, test_cn |
| 12 | Multi-sample clustering preserves sample identity and posterior weights. See the variational objective and backend notes. | test_clonality, test_regressions, technical-report.md |
| 13 | Soft clips, indels, MNVs, adapters, compressed input, swaps and X BAF have synthetic controls. | test_reads_cells |
| 14 | Mean ploidy, coverage scaling, purity intervals and identifiability have separate representations. | test_cn, test_regressions |
| 15 | Commands share options, saved screens work with run and integrate, and cells and qc have entry points. | test_pipeline_and_cli, test_regressions, reference.md |
| 16 | Python 3.12 CI installs all extras. Tests include GRCh37, GC variation, XX, breakpoint mapping, IPD headers, samtools fallback and more than one barcode batch. | .github/workflows/ci.yml, test_reads_cells, test_cn |
| 17 | Both human builds, Class II, custom spans and panel overrides are supported. A custom MHC span and sequence do not change the human CN model. | flyby/loci.py, test_regressions, reference.md |
| 18 | Stage functions take structured inputs and settings. Records, loci and parsing have shared modules. Lazy top-level exports preserve older explicit imports. | flyby/models.py, settings.py, loci.py, common.py, test_discovery |
| 19 | Exports retain dosage, uncertainty, depth information, missing counts, warnings and parameters. Bulk TPM stays out of normalized allele fields. | test_evidence, test_regressions, io.md |
| 20 | Build, sample, file, coordinate and index errors have actionable diagnostics. | test_regressions, test_reads_cells |
| 21 | Unsupported HRD and TMB results are omitted. Concordance lives in QC. Unphased events are reported at locus level. | flyby/models.py, test_evidence |
| 22 | Shared readers, CRAM reference, GC and tumor-only capture coverage are available. | test_reads_cells, test_rna_workflow |
| 23 | CLI, Python, schemas, coordinate conventions and model assumptions are documented. | reference.md, io.md, technical-report.md |
| 24 | Settings centralize analysis options. Shared normal support and assay-specific penalties use consistent defaults. Internal model constants remain fixed. | flyby/settings.py, common.py, reference.md |
| 25 | Locus CN, potential disruption and independently inferred type have distinct names. Older output aliases remain available. | flyby/models.py, quality.py, test_lineage |
| 26 | Binary searches, vectorized splits, grouped site queries, targeted cell scanning and combined counts and bias reduce redundant work. Supplied counts bypass the corresponding HLA alignment scan. | flyby/cn.py, reads.py, test_reads_cells, benchmarks.md |
| 27 | Bare invocation, recursive option descriptions, lazy help and shell completion work from an installed wheel. | test_discovery, check_wheel.py |
| 28 | Scripts honor PYTHON, resolve the checkout and forward pytest arguments. CI checks import, versions, CLI and packaged data outside the checkout. | test.sh, lint.sh, develop.sh, .github/workflows/ci.yml |

These are software regression checks. [RNA validation](rna-validation.md) and [other benchmarks](benchmarks.md) describe the available scientific evidence and its limits. A full untargeted single-cell mismatch scan still scales with covered bases. Use a target BED for focused discovery.
