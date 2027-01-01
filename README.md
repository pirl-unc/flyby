# Flyby

Flyby gives a first look at one specimen's tumor genome, gene expression and immune landscape. Start with a mutation list, matched depth bins, gene TPM, aligned reads or single-cell counts. Run the same command with more evidence to refine the profile. Open **summary.md** first, then inspect the tables behind each finding.

Flyby is exploratory research software for human GRCh37 and GRCh38 data. It cannot diagnose cancer, certify a normal specimen or establish treatment eligibility. It makes no therapy recommendations.

Install from [PyPI](https://pypi.org/project/flyby/) with `pip install flyby` or add extras such as `pip install 'flyby[bam,rna]'`.

## Choose a workflow

| Goal | Command | First result to inspect |
|---|---|---|
| Profile one specimen | `flyby run --somatic-vcf calls.vcf -o results --summary` | `results/summary.md` |
| Check multiple libraries | `flyby patient --manifest case.yaml --sites-vcf panel.vcf.gz --summary -o qc.json` | Identity and mixture flags |
| Compare HLA alternatives for one library | `flyby rank-hla --bam normal.bam --assay wes --platform short --summary -o hla.json` | Calls and review flags |

Run `flyby` for the command list, `flyby run --help` for common inputs and
`flyby run --help-all` for all settings. These examples assume GRCh38.
The patient manifest records each library's build.

Progress goes to stderr in a terminal. Use `--progress` for captured logs,
`--no-progress` to disable it or `--quiet` to suppress both progress and
standard output. The three commands above accept `--summary` to print a
short report. Keep `-o` to save the full result. Without `--summary`, existing
JSON and file output work as before. The Python APIs `run`, `rank_hla`
and `profile_patient` accept an optional `progress=callback` taking a single
message. They stay silent by default.

## How to use Flyby

Use `flyby run` for **one specimen**. Give it the measurements you have, open `summary.md`, then check the observations in the linked tables. You can add evidence on a later run. Keep runs in separate directories so an earlier result is always available for comparison.

**Start with RNA.** A gene TPM table gives you immune expression and lineage markers. The same command compares 144 tumor cohorts and 18 broad cell-line lineages, then estimates background RNA.

```sh
flyby run --sample-id biopsy --expression-tpm genes.tsv -o out/rna
```

A symbol and TPM table works with the base installation. The [RNA extra](#optional-dependencies) adds an Ensembl index and Pirlygenes panels. The wheel includes the [offline RNA references](docs/reference.md#rna-references). The default runs without Trufflepig. For well-covered solid tumors Flyby also estimates the RNA fraction under an explicit mixture assumption. This low-confidence estimate cannot constrain DNA purity. See [measurements and limitations](docs/rna-validation.md). **RNA left after background subtraction can include unmodeled cells.** It is never used as DNA purity.

The summary shows the strongest lineage marker panels and the genes behind them. HLA-A, HLA-B and HLA-C have a dedicated table. Gene TPM measures total abundance. To see the fraction of assigned RNA reads for each allele, add an indexed RNA alignment and the typed pair, or a JSON file of allele counts.

```sh
flyby run --expression-tpm genes.tsv --rna-bam rna.bam \
  --typed-alleles 'B*08:01,B*40:02' --hla-fasta hla_nuc.fasta -o out/typed
```

**Add DNA and RNA reads.** To check which DNA variants have support in transcripts, use calls and an indexed RNA alignment from the same specimen and build. Add `--alleles` if known. For a quick offline run without a reference panel, skip HLA candidate search.

```sh
flyby run --sample-id biopsy --expression-tpm genes.tsv --somatic-vcf somatic.vcf.gz \
  --rna-bam rna.bam --no-infer-hla -o out/joint
```

Look in `mutations.tsv` for DNA sites and their RNA counts. A blank count is missing evidence. Zero ALT reads with positive depth means the site was measured. Check `immune_genes.tsv` for gene expression alongside possible disruption. Add matched depth bins for copy number and to refine DNA purity and clonality.

**Use the other commands when you need a specific artifact.** `flyby rna` produces JSON for other software. `flyby screen` saves preliminary evidence as YAML, useful if calls arrive later. Supply the RNA alignment again to measure any new DNA sites. An RNA BAM by itself supplies read QC and potential HLA evidence. Gene-level TPM is needed for bulk expression.

## Try it

From this checkout in a Python 3.11+ environment, run the synthetic example.

```sh
python -m pip install -e .
flyby run --patient-id demo --sample-id biopsy \
  --somatic-vcf examples/somatic.vcf --expression-tsv examples/expression.tsv \
  -o out/demo
```

The example has two groups of allele fractions, high bulk B2M expression and a synthetic predicted stop in B2M. Both observations belong in the report. A stop in one copy does not establish total loss of function. All 16 passing alleles appear in `mutations.tsv`. The model assumes diploid loci because the example has no depth bins.

The same analysis is available from Python.

```python
import flyby

sample = flyby.run(
    somatic_vcf="examples/somatic.vcf",
    expression_tpm="examples/expression.tsv",
    output_dir="out/python",
)
print(sample.purity)
print(sample.qc["sample_assessment"])
print(flyby.summary_markdown(sample))
```

### Compare runs across visits

Use [patient QC](docs/patient.md) before combining evidence across normal DNA,
tumor DNA and RNA. The [example manifest](examples/patient.yaml) shows multiple
normals, lesions and visits with short and long reads. Substitute your own
indexed alignments and build-matched common SNP panel.

```sh
flyby patient --manifest patient.yaml --sites-vcf panel.vcf.gz --as-of-day 42 -o qc.json
```

Check `review_required` and each pair's status. Add `--joint-hla` for
[provisional patient HLA comparisons](docs/joint-hla.md) after all runs
pass identity screening. This opt-in report contains allele names. Inspect
`joint_hla.review_loci` and each decision before using the result.
Use [`--joint-hla shared`](docs/shared-hla.md) to score the same candidate
pairs against each library's fragments and compare allele balance across
samples. This experimental mode also returns the original consensus.
For a short table with review flags and a full compressed report, run

```sh
flyby patient --manifest patient.yaml --sites-vcf panel.vcf.gz \
  --joint-hla shared --summary -o patient.json.gz
```

A single reported name leaves the second copy unresolved. The [review
criteria and paired benchmarks](docs/hla-reliability.md) explain when a
library can change a call and how often that helped in testing.

For DNA comparisons with an independent normal, check each pair's
`mixtures` for directional evidence of unrelated DNA. Add a `somatic_vcf`
to a tumor DNA run and use `--track-somatic` to distinguish shared SNVs,
low coverage, trace signal and well-covered zero counts across visits.
See [patient evidence](docs/patient.md#directional-dna-mixture-screening).

For single-library [HLA ranking](docs/hla-ranking.md), try
`--realign` for HLA-B in short-read WES or WGS, or `--extend-ont` for ONT genomes.
Both retain the original calls and report experimental alternatives.
Use `--hla-cache /path/to/index` on repeated `rank-hla` and `patient --joint-hla`
runs to reuse the reference across processes. See the [matched DNA evaluation](docs/multimodal-hla.md).
See also the [earlier benchmarks](docs/evidence-cycle.md#results-in-0229).

### Choose inputs

| Available data | Add to `flyby run` | What to expect |
|---|---|---|
| WGS | `--tumor-bam tumor.bam --normal-bam normal.bam` | Matched depth and rough segmentation. A tumor BAM alone gives relative coverage. |
| WES | `--assay wes --targets capture.bed` with paired BAMs | Capture depth and a wider purity sensitivity range. |
| Precomputed depth | `--cn-bins bins.json` | Skip alignment depth extraction. Optional minor BAF supports allelic imbalance. |
| Germline sites | `--germline-vcf sites.vcf.gz` with paired BAMs | Estimate BAF from normal heterozygotes and check discordant genotypes. |
| Somatic sites | `--somatic-vcf calls.vcf.gz` | Allele counts, consequences and conditional clonality where supported. |
| Additional calls | `--coding-vcf coding.vcf --sv-vcf structural.vcf` | Merge duplicate alleles, annotate SVs and guide segmentation. |
| Expression | `--expression-tsv genes.tsv` | Immune genes and marker scores. Add `--background-tpm control.tsv` for mixture scenarios. |
| RNA allele evidence | `--rna-bam rna.bam` or `--rna-vcf rna.vcf` | Read support at DNA variant sites. An RNA VCF can arrive first. RNA BAM can also give HLA balance. |
| HLA | `--alleles 'HLA-A*01:01,HLA-A*02:01' --hla-fasta alleles.fa` | Count discriminating reads in available DNA and RNA alignments. |
| Single cells | `--cells cells.h5ad --reference-cluster immune` | Cluster expression, relative dosage windows with gene positions and candidate tumor clusters. |
| Barcoded alignments | `--cell-bam cells.bam --cell-reference genome.fa` with cells | Count known alleles and discover candidate RNA mismatches. The optional FASTA enables a full scan. |
| Sequence QC | `--reads reads.fastq.gz --contaminant-fasta markers.fa` | Sample base qualities, adapters and supplied nonhuman markers. Raw FASTQ alone provides QC. |

Use a separate output directory per specimen and run. The default DNA model is WGS. All eligible mutations enter the clonality fit by default, including noncoding variants. Choose `--assay wes` or `--assay panel` for capture. Specify `--preservation ffpe` for fixation warnings and broader ranges. Supply `--tumor-sample` and `--normal-sample` for ambiguous VCF columns. Use `--purity 0.65` to condition estimates on an independent measurement.

### Optional dependencies

Install only the extras you need, for example `python -m pip install -e '.[bam,parakeet]'`.

| Extra | Purpose |
|---|---|
| `bam` | Pysam for indexed BAM, CB barcodes, pileups and FASTQ |
| `realign` | Pysam and edlib for selective genomic HLA realignment |
| `rna` | Expanded Pirlygenes marker panels and Ensembl gene index |
| `completion` | Shell completion via argcomplete |
| `trufflepig` | Optional external RNA decomposition and reference-calibrated tumor content |
| `singlecell` | AnnData input. TSV and NumPy work in the base install. |
| `parakeet` | Compiled CN grid, clonality and HLA lookup kernels |
| `all` | All analysis extras |

The first alignment run with MHC reads can download a pinned IPD-IMGT/HLA FASTA via Datacache. Supply a local `--hla-fasta` for offline use. Without typed alleles, `--no-infer-hla` skips candidate search. In [32 reserved exomes](docs/hla-wes.md), blind class I typing with `--assay wes` recovered 170/185 expected two-field alleles. All three loci agreed with independent typing for 19/32 donors. See also the [matched WGS and RNA results](docs/hla-assays.md). Supply independent typing for allele-level analysis.

### Run stages separately

```python
import flyby

bins = "tests/fixtures/real_melanoma_shard_cn_bins.json"
preview = flyby.screen(patient_id="example", depth_bins=bins)
refined = flyby.run(screen_result=preview, depth_bins=bins,
                    expression_tpm={"B2M": 18.0, "TAP1": 4.0})
print(refined.cn.inferred_sex)
```

Pass the original bins again for a joint refit. Without bins the previous segments stay fixed. Keep evidence from different specimens separate. Individual entry points include `profile_cn`, `contextualize_rna`, `profile_hla`, `annotate_svs`, `estimate_purity`, `fit_clonality`, `profile_cells` and `read_qc`. The CLI has `screen`, `cn`, `rna`, `sv`, `clone`, `hla`, `cells` and `qc` subcommands. `integrate` runs the same analysis as `run`.

- [Input formats and output tables](https://github.com/pirl-unc/flyby/blob/main/docs/io.md)
- [Command and Python reference](https://github.com/pirl-unc/flyby/blob/main/docs/reference.md)
- [Public benchmarks and known errors](https://github.com/pirl-unc/flyby/blob/main/docs/benchmarks.md)
- [Methods, limitations and validation](https://github.com/pirl-unc/flyby/blob/main/docs/technical-report.md)
- [Development and release checks](https://github.com/pirl-unc/flyby/blob/main/RELEASING.md)

Flyby was originally named Ponder. Use `flyby` for the distribution, import and executable. The GitHub project currently lives at [pirl-unc/flyby](https://github.com/pirl-unc/flyby).
