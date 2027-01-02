# Flyby command and Python reference

Start with [input formats](io.md). All flags follow the command name. Files are read from the local filesystem. Text inputs support plain, gzip or BGZF files (.gz, .bgz, .bgzf). For alignments install `flyby[bam]`. Add `--reference-filename genome.fa` for CRAM and GC estimates from an indexed FASTA. Use `--genome-build GRCh37` or the default GRCh38. There is no build conversion.

Run `flyby` for a command index. For Bash completion, install `flyby[completion]` and run `eval "$(register-python-argcomplete flyby)"` in the shell.

## Commands

| Command | Evidence | Output via `-o` or `--output` |
|---|---|---|
| `flyby run` or `integrate` | Any supported subset for one specimen | Required new or empty results directory |
| `flyby screen` | Preliminary DNA, RNA or HLA measurements | Reusable screen YAML |
| `flyby cn` | Depth bins or tumor BAM, optional normal, VCFs, targets, prior | CN segments TSV, or relative depth TSV without a normal |
| `flyby clone` | Count-supported variants and supplied or estimable purity | Clonality TSV |
| `flyby sv` | Structural VCF, optional CN evidence | Annotated SV TSV |
| `flyby rna` | Expression, RNA VCF, aligned RNA or HLA counts | RNA context JSON |
| `flyby hla` | Alleles, counts, alignments or other immune evidence | Vaxrank MHC JSON |
| `flyby rank-hla` | [Blind class I alternatives](hla-ranking.md) from one alignment | Ranked HLA JSON |
| `flyby cells` | Cell counts, optional reference and barcode evidence | Directory with cell tables and report |
| `flyby qc` | Reads or other specimen evidence | QC JSON |
| `flyby patient` | [Patient manifest](patient.md) and common marker VCF | Pairwise identity and mixture checks, optional [joint HLA](shared-hla.md) and somatic tracking |

Commands print a summary or the requested document when no file is given. Use `--quiet` to suppress stdout for single-specimen commands. `flyby COMMAND --help` lists flags and numerical defaults. Use `--no-scan-depth` to skip automatic BAM depth extraction and `--no-fit-mutations` to skip cluster fitting in a full run. The qc, rna and hla commands skip untargeted coverage scans unless explicitly requested with `--scan-depth` or needed for germline evidence. The original `--output-dir`, `--output-tsv` and `--output-json` aliases work for their corresponding output types.

```sh
flyby screen --expression-tpm examples/expression.tsv -o screen.yaml
flyby run --screen-yaml screen.yaml --somatic-vcf examples/somatic.vcf -o results
flyby clone --somatic-vcf examples/somatic.vcf --purity 0.65 -o fit.tsv --quiet
```

Screens retain preliminary CN, patient, sample, build, typed alleles, measured allele counts, RNA context and warnings. Flyby stores the typed panel even when some alleles have no counts. A new explicit `--typed-alleles` panel overrides the saved one. Screens written before 0.2.6 can only recover alleles named in the counts. Resupply the typed panel when reusing an older screen with incomplete counts. RNA variant counts can be reused at matching DNA sites. Rerun with the RNA BAM to cover new sites. Changing the cancer-type hint, RNA mode, minimum genes or cell-line cutoff refits RNA using saved TPM. A marker screen followed by a default run therefore gets automatic decomposition. Pass `--rna-mode markers` again to keep marker scoring only. An explicit Python `rna_context` retains its fit unless you change the hint or provide expression. Supply original depth bins to refit CN. Repeat assay and preservation settings at integration. Provisional RNA matches are stored separately and remain unassessed after integration. Use the full run to retain read QC and all somatic records.

## Evidence and options

- `--depth-bins` (`--cn-bins`), `--tumor-bam`, `--normal-bam`, `--germline-vcf`, `--targets` and `--bin-size` control DNA input. `--assay` accepts wgs, wes or panel. `--preservation` accepts unknown, fresh, frozen or ffpe.
- `--somatic-vcf`, `--coding-vcf` and `--sv-vcf` take passing calls. Use `--tumor-sample`, `--normal-sample` and `--rna-sample` for VCF column names. `--sample-id` labels results. `--purity` fixes the DNA fraction. `--inferred-sex XY` or `--inferred-sex XX` supplies the karyotype for copy number and variant-only clonality. `--min-depth` and `--min-alt` filter clonality fits. `--max-clonality-variants` (`--max-variants`) is an optional hard budget across distinct mutations with coding priority. Omit it to fit every eligible WGS mutation.
- The default `--rna-mode auto` uses local references for tables with at least 200 genes. `--rna-min-genes` adjusts the minimum. Use `markers` to skip references or `trufflepig` to request the optional external model. Python accepts the same `rna_mode` values in `run`, `screen` and `contextualize_rna`.
- `--expression-tpm` (`--expression-tsv`), `--background-tpm`, `--cancer-type-hint` (`--cancer-type`), `--rna-bam` and `--rna-vcf` supply RNA evidence. `--rna-purity-prior` can constrain a DNA fit. Check sensitivity with `--rna-purity-weight 0`.
- `--typed-alleles` (`--alleles`) accepts comma-separated names. `--hla-dna-counts`, `--normal-hla-dna-counts` and `--hla-rna-counts` accept JSON files such as `{"A*01:01": 20, "A*02:01": 0}`. `--hla-fasta` overrides the reference for every supplied assay. `--no-infer-hla` turns off blind matching. Add `--include-class-ii` to search DRB1, DQA1, DQB1, DPA1 and DPB1 as well as A, B and C.
- `--gene-bed` reads one BED4 span per gene. Column four is the gene symbol. It overrides built-in spans and supplies cell gene positions. For a custom MHC contig, provide its actual name, a matching FASTA and typed alleles recognized by MHCgnomes. Human autosome, karyotype and immune-panel assumptions still apply to the other analyses.
- `--cells`, `--cell-layer`, `--cluster-col`, `--cell-evidence`, `--tumor-cluster` and `--reference-cluster` describe the matrix and comparisons. `--cell-bam` supplies known-site evidence. `--cell-reference` enables mismatch discovery. Use `--cell-targets` to limit discovery to BED regions, and `--cell-min-alt`, `--cell-min-vaf` or `--no-deduplicate-umis` to change support rules.
- `--reads`, `--read-limit`, `--contaminant-fasta` and repeatable `--nonhuman-contig CONTIG=NAME` control QC. `--backend numpy` uses the reference implementation. The default auto mode selects a working Parakeet backend where available. A requested Metal backend uses NumPy for double-precision clonality and records a warning.

## Blind HLA typing from DNA and RNA

When HLA typing is absent, Flyby uses read linkage and depth to
search one class I locus at a time. It uses genomic templates for WES and
WGS and spliced templates for bulk RNA. The same search accepts short and
long reads. It uses the sequence of primary reads on locus-specific HLA
contigs as well as reads in the genome interval. The contig name is never
a genotype call. When several assays are supplied, Flyby still searches
normal DNA, tumor DNA, RNA and then cells in order for unresolved loci.
This describes `flyby run`. Use [`flyby patient --joint-hla shared`](shared-hla.md)
to test a common inherited genotype across identity-verified libraries.
For [single-library ranking](hla-ranking.md), `rank-hla` accepts WES, WGS,
RNA and scRNA with corrected cell and molecule tags.

For the Python sequence interface, pass one locus and use
`infer_hla_candidates(reads, references, genomic=True)` for genomic
templates, `wes=True` for exome capture or `rna=True` for coding sequences.
In 0.2.24, `--assay wes` also [links primary mates](hla-wes.md) for blind
class I discovery from alignments. Direct sequence input lacks mate metadata. The default direct interface,
cell-only discovery, class II, sparse coverage and nondefault word lengths
retain their previous scoring paths. Supplied genotypes bypass discovery.
Read the [accuracy results and limitations](hla-assays.md) before using a
provisional match. A singleton cannot establish homozygosity or allele loss.

## RNA references

The installed wheel includes compact references for tumor cohort ranking, cell-line comparison, immune and stromal subtraction and an exploratory RNA mixture estimate. No cache preparation is needed. Use gene symbols on a minimal worker. The RNA extra adds Ensembl mapping and broader marker panels. HLA reference sequences are separate. Pass `--hla-fasta` for offline alignment analysis.

`auto` uses only local data. The independent `rna_purity_estimate` requires broad TPM coverage, an assumed solid tumor lineage and both background components. It stays low confidence and never becomes an automatic DNA prior. Missing estimates stay null. To reproduce the older model, install `flyby[trufflepig]` and request `--rna-mode trufflepig` explicitly. See [reference inputs, validation and limitations](rna-validation.md).

## Comparing RNA libraries

Supply one JSON file to `--hla-rna-counts` or use the same mapping in Python. Use only libraries from the same specimen with the same typed panel.

```python
import flyby

profile = flyby.run(
    hla_rna_counts={
        "short": {"C*03:04": 14603, "C*07:06": 39494},
        "long": {"C*03:04": 4137, "C*07:06": 1514},
    },
)
print(profile.qc["hla_rna_conflicts"])  # ['HLA-C']
```

A complete pair in a library needs at least 20 assigned reads by default for a share. Flyby flags opposite directions when each library favors one allele by at least 60 to 40 and the squared count difference exceeds 3.8416 times total depth. This score-test rule screens for disagreement. It cannot identify the cause. For conflicting genes Flyby withholds the pooled ratio and RNA silencing call, retaining DNA evidence. Other complete pairs pool by read count. Missing counts in different libraries cannot be combined into a pair.

## Python

```python
import flyby

inputs = flyby.Inputs(patient_id="demo", somatic_vcf="examples/somatic.vcf")
settings = flyby.Settings(assay="wes", backend="numpy", min_depth=12)
profile = flyby.run(inputs, settings, expression_tpm="examples/expression.tsv")
print(profile.qc["sample_assessment"], profile.purity.to_dict())
print(flyby.hla_expression(profile)["HLA-B"])

# Independent lineage screen, no background subtraction
lineage = flyby.estimate_lineage("examples/expression.tsv")
print(lineage["status"], lineage["leading_panel"], lineage["evidence"])
```

`run` returns a `TumorProfile` and only writes files if you pass `output_dir`. Flat keywords override the corresponding `Inputs` and `Settings` fields. Use `help(flyby.Settings)` for all thresholds. Input records include `DepthBin`, `Variant`, `SvEvent` and `CellData`. Records are defined in `flyby.models`. Container objects expose ordinary Python dictionaries, lists and matrices. Treat these as read-only while reusing a result.

`read_variants(path)` streams one `Variant` per passing ALT. `profile_cn(bins)`, `profile_hla(typed_alleles, ...)`, `profile_cells(data, ...)`, `contextualize_rna(expression_tpm)`, `annotate_svs(events, cn_result)` and `fit_clonality(rows)` can run independently. `screen(..., output_yaml=path)` and `load_screen_yaml(path)` return a `ScreenResult`. Pass it as `screen_result` to `run`. Use `flyby.evidence.mutation_table(profile)` to stream the fitted and excluded rows. Use `flyby.report.write_profile(profile, output_dir)` to export a previous run.
