# Flyby input and output guide

## One run, one specimen

Supply independent sources from the same specimen and genome build. See the [CLI and Python reference](reference.md) for option names and a screen round trip. The patient ID groups results and the sample ID identifies the specimen. A VCF column selector is independent of the sample ID. Use explicit column names for paired calls. Without an explicit normal, the small variant reader uses a unique control labelled normal, blood or germline. Other columns do not supply matched control evidence. Flyby reads GRCh38 by default. Use `--genome-build GRCh37` for GRCh37. Numeric contigs and their `chr` equivalents are interchangeable. There is no liftover.

Python and JSON read counts must be nonnegative integers. Python accepts NumPy integer scalars and converts them to built-in integers for reports. Use mean depths for coverage bins and TPM for expression. Those inputs can be fractional.

### DNA

- Depth JSON accepts a list or an object with a `bins` list. Each record has `chrom`, `start`, `end`, `tumor_depth` and `normal_depth`. Optional fields include `gc_fraction`, `minor_baf` (0 to 0.5) and `n_het_snps`. Supply sorted, nonoverlapping 0-based half-open intervals. See the [example shard](../tests/fixtures/real_melanoma_shard_cn_bins.json).
- Use coordinate-sorted indexed BAMs or CRAMs aligned to the same reference. Flyby counts aligned bases within 1 Mb WGS bins or explicit nonoverlapping BED targets. Pileups use primary, nonduplicate, passing alignments with mapping quality at least 20 and base quality at least 20. An insertion needs a read spanning the junction. Reads ending at the anchor are uninformative. Long and short reads use the same thresholds. Supply processed bins to use platform-specific corrections.
- `--germline-vcf` supplies SNP positions. Include homozygous and heterozygous loci for identity checks. Flyby uses a deterministic reservoir of up to 20,000 passing biallelic autosomal or X SNVs, sampled in adjacent groups of eight. Observed normal fractions between 0.3 and 0.7 at depth at least 15 in both DNA samples supply minor BAF. A bin needs three sites. Precomputed BAF takes precedence.
- Somatic VCF or VCF.gz must have a #CHROM header. FILTER PASS and dot are retained. Normalize coordinates and left-align indels before combining files. FORMAT/AD is preferred. FORMAT/DP with FORMAT/AF or VAF gives rounded counts. A sites-only VCF may specify INFO/TUMOR_VAF or INFO/VAF. Population INFO/AF is ignored. VCF ALT records are evaluated separately. Matched RNA VCF must use the same REF and ALT representation. If one VCF contains DNA and RNA, select distinct tumor and RNA columns. An automatically identified normal must also be distinct. Flyby checks each ALT against the tumor genotype, or positive tumor support if the genotype is missing. RNA-only observations stay in `rna_variants.tsv`.
- Multiallelic AD needs a count for each ALT. A partial vector can use a valid DP denominator for measured alleles. Conflicting ALT counts at equal depth for the same allele and specimen require resolution before merging.
- Optional consequences come from SnpEff ANN, VEP CSQ with a declared Format header, or GENE and EFFECT fields for biallelic calls. [Example VCF](../examples/somatic.vcf) uses synthetic annotations. Unannotated overlap cannot establish damage.
- Structural variant VCF should include SVTYPE, a mate or END where applicable and read support. Currently the reader requires at least two supporting reads from INFO/SUPPORT or a supported sample field. Split multiallelic SVs into biallelic rows first. Flyby skips ordinary SNVs and gVCF placeholders. In a multisample file, use `--normal-sample` to distinguish multiple possible controls. The selected tumor’s FORMAT fraction or counts take precedence over site-wide VAF. Provide pre-parsed `SvEvent` objects through Python to use other callsets.

### RNA, HLA and QC

The `flyby rna` JSON separates `lineage` from the reference model and the supplied cancer type. See the [marker rules](technical-report.md#interpretation). `hla_expression` is keyed by HLA gene. Each entry has gene-level `tpm`, allele read `counts`, `shares` of assigned reads and a `status`. Empty shares mean the comparison was unavailable. Null is missing and zero is measured. `hla.tsv` retains the raw observations and fractions, including low-support evidence. Avoid converting the read shares to allele TPM. The fraction of reads that cover discriminating sequence can differ between alleles and libraries.

In automatic mode `lineage.references` records the measured marker count, the number of cohorts available and compared, status and top matches. Similarities are descriptive. The HPA method (`source=flyby_hpa`) reports fractions for fitted background components and remaining RNA. A protected or unavailable component is omitted, while a fitted zero remains zero. The CLI run summary exposes `rna_background` and `rna_residual` separately from `rna_content`. Only a separate tumor-content estimate can enter `purity_evidence.json`. The native method `flyby_hpa_mixture` carries QC flags `low_confidence` and `synthetic_mixture_reference`. Its range is an uncalibrated error summary. See [validation](rna-validation.md).

Give one specimen per CSV or TSV. Use a gene symbol column (`gene_symbol`, `gene_name`, `symbol` or `gene`) and `TPM`. Kallisto gene tables with `abundance`, `counts` and `length` use the abundance column as TPM. Counts alone are insufficient. Aggregate transcripts to gene-level TPM first. Flyby uppercases symbols and keeps the maximum for repeated names. Values must be finite and nonnegative. Omitted genes remain unassessed.

For Ensembl gene IDs, install `flyby[rna]` and provide `gene_id`, `ensembl_gene_id` or `ensembl_id`. Flyby prefers explicit gene names, strips Ensembl version suffixes and looks up IDs in Pirlygenes. Unmatched IDs in mixed tables stay in `gene_tpm` for review. An entirely unresolved table of Ensembl IDs raises an error. Supply gene symbols to use the base installation.

An indexed RNA alignment contributes read QC, allele evidence and counts at supplied DNA sites. An RNA VCF may be supplied alone or with DNA calls. Use `--rna-sample` for the RNA column. Shared VCFs require separate explicit DNA and RNA sample names. Measured counts from a screen are reused, with new VCF measurements taking precedence for the same allele. RNA BAM pileups fill missing observations. RNA-only alleles never enter DNA purity or clonality calculations.

`flyby rna` writes an RNA context JSON. `gene_tpm` holds bulk measurements. `variant_counts` maps normalized allele keys to `[depth, ALT]` pairs. `hla_rna_counts` contains supplied or typed measurements. `provisional_hla_rna_counts` separates evidence from blind matching. The output includes warnings and, for an RNA alignment, `read_qc`. `rna_purity_estimate`, `purity_range` and `rna_purity_confidence` describe the reference model. The residual fraction is the share left after background subtraction.

HLA nucleotide FASTA can use names like `>HLA-A*02:01` or IPD headers. A short list of personal references is faster. For automatic matching, provide a panel that includes competitors. Allele counts in Python are plain allele-to-count mappings. Specify an explicit zero for a measured allele with no support. An omitted allele is missing evidence.

Use `--nonhuman-contig decoy_name=control` for labelled decoys in the alignment reference. Repeat per decoy. `--contaminant-fasta` accepts a small set of preselected diagnostic marker sequences with a distinct name per target. Use markers checked against the host. An indexed BAM or CRAM with a supplied marker FASTA gets a separate scan of up to 50,000 unplaced reads. CRAI indexes lack genome-wide read totals. For CRAM, Flyby queries labelled decoy contigs directly, omits unavailable totals and uses the prefix sample for the unmapped fraction. Keep the two samples separate because they can overlap. Flyby performs no taxonomic classification of unknown organisms.

### Single cells

Supply nonnegative raw counts, one unique cell barcode per row and unique gene symbols. Remove empty cells. TSV starts with `cell`, `cluster`, then one column per gene. Leave all cluster fields empty to try an exploratory two-way split. For H5AD, use counts in X, barcodes in obs_names, gene symbols in var_names and optional obs.cluster, obs.leiden or obs.louvain. Gene positions in var.chrom and var.start enable ordered expression windows. Python accepts a dense or sparse `CellData` matrix and a positions mapping into (chromosome, start).

Optional `--cell-evidence` accepts tab-separated rows. Separate tables can use just the corresponding columns.

```text
cell	mutation_id	depth	alt_count	allele	count
cell1	chr1:123:A:G	5	2
cell2	chr1:123:A:G	6	0
cell1				HLA-A*01:01	9
cell1				HLA-A*02:01	3
```

Use the exact CB tag values from the alignment, including barcode suffixes. Explicit control depths matter. Barcode-tagged BAMs supply counts at known sites and HLA read support. An indexed matching genome FASTA enables an additional slow scan for recurrent transcript mismatches. No RNA-only mismatch is promoted to a somatic DNA call. Use a reviewed tumor or control label when available.

## Read the results

| File | Contents |
|---|---|
| `summary.md` | Specimen overview, quality warnings, purity, copy number, composition, immune findings and CCF clusters |
| `tumor_state.yaml` | Structured summary. CN segments are 0-based half-open here. |
| `qc.json` | Read sample, index totals, paired evidence, potential contamination and sample assessment |
| `purity_evidence.json` | Magnetar specimen-level estimates. RNA and DNA have different units. |
| `cn_segments.tsv` | Matched CN segments in 1-based inclusive coordinates |
| `relative_depth.tsv` | Unmatched WGS or target depth relative to the nonzero autosomal median |
| `hla_rna_libraries.tsv` | One row per supplied `gene library allele` with `reads` and within-pair `share` when measurable. The original mapping is in `rna_context.hla_rna_libraries`. See `qc.hla_rna_conflicts` for reversals. |
| `rna_cell_lines.tsv` | Three broad cell-line matches with `lineage`, unbounded `score` and highest contributing genes in `support`. Also in `lineage.cell_lines` in the RNA context. |
| `rna_cohorts.tsv` | Up to five matching `cohort` codes, `similarity`, number of `shared` markers and genes contributing most to the similarity in `support` |
| `lineage.tsv` | Supported panels with `kind`, `panel`, median log2(TPM + 1) `score`, positive markers `measured` (including measured zeros), `panel_size` and comma-separated genes above threshold in `support` |
| `rna_variants.tsv` | Measured transcript evidence, including RNA-only calls with counts |
| `mutations.tsv` | Every distinct passing small ALT, counts, RNA support, effects, read bias, CCF and fit status |
| `clonality.tsv` | Fitted CCFs with PyClone-style columns and canonical Vaxrank dna_ccf |
| `sv_annotations.tsv` | Structural overlaps, breakends and available CN reconciliation |
| `immune_genes.tsv` | Expression, dosage, possible impairment and RNA support per gene |
| `hla.tsv` | Per-allele read counts, within-gene fractions and supporting notes |
| `mhc_allele_status.json` | Vaxrank bundle with conservative status translation |
| `cells.tsv`, `cell_*.tsv` | Cluster assignments, expression, markers, relative shifts, allele balance, variant comparisons and recruitment |

Every run includes the immune panel and MHC JSON, even when all entries are unassessed. Other observation tables require rows. Empty numeric fields indicate unavailable estimates. Read `fit_status` before interpreting CCF. In `cell_membership.tsv`, round zero marks seed cells and a blank round means the cell was never recruited. Missing coverage is not a negative observation.

## Table columns

TSV coordinates use 1-based inclusive positions, except cell window positions which use the source gene annotations. Allele fractions and probabilities are on a 0–1 scale. Empty strings mean unavailable values or empty lists. A zero is a measurement. The following groups describe columns by purpose.

| Table | Columns and units |
|---|---|
| `cn_segments` | `chrom start end` span the segment. `cn_major cn_minor cn_total` are fitted integer copies. `log2_ratio` is the corrected median and `minor_baf` the minor allele fraction. `loh is_par` are flags. `n_bins` counts segmentation units after any WES pooling. `subclonal_cn` reports continuous CN when it differs from the integer by ≥0.25, which can also reflect noise. |
| `relative_depth` | `chrom start end depth depth_ratio` give interval, aligned bases per base and ratio to the autosomal median. |
| `rna_variants` | `mutation_id rna_depth rna_alt in_dna_calls` give the exact allele, RNA counts and whether it appears in the DNA calls. Missing sites cannot establish absence. |
| `mutations` | `mutation_id chrom pos ref alt` key the allele. `depth alt_count vaf normal_depth normal_alt rna_depth rna_alt` retain counts by assay. `coding effects read_bias` describe annotation and QC. `cn_source normal_cn cn_total cn_major cn_minor` describe dosage. `fit_status cluster_id ccf cellular_prevalence_std cluster_probability` describe the model. `ccf_single_copy ccf_sensitivity_low ccf_sensitivity_high` are conditional estimates. |
| `clonality` | `mutation_id sample_id cluster_id` identify observed assignments. `cellular_prevalence` and `dna_ccf` are the same estimate. `cellular_prevalence_std` is posterior spread. `cluster_assignment_prob` is assignment probability. `source_tool` identifies Flyby. |
| `sv_annotations` | `sv_id chrom1 pos1 chrom2 pos2 svtype haplotype is_unmated` describe breakends. `support_reads vaf normal_support normal_vaf` describe evidence. `left_cn right_cn delta_cn` refer to breakend one, `mate_cn` to the second. `jcn sv_ccf cn_consistent` describe reconciliation. `event_class cluster_id affected_genes immune_impact` are exploratory labels. |
| `immune_genes` | `gene category cn_major cn_minor cn_total loh homozygous_deletion` identify the locus and estimated dosage. `somatic_variants disrupting_svs potential_loss_of_function expressed_variants` list events. `potential_disruption` (legacy alias `disrupted`) flags possible impairment. `expression relative_expression rna_tpm background_tpm` give category, within-panel rank and measured TPM. `tumor_tpm_rna_model tumor_tpm_equal_yield tpm_at_lower_purity tpm_at_upper_purity` give conditional TPM. `expected_bulk_dna_ratio tumor_cluster_log2_fold summary` give DNA and cluster comparisons and interpretation. |
| `hla` | `allele gene status inferred` label the call. `dna_reads normal_dna_reads rna_reads` are discriminating reads. `dna_fraction normal_fraction rna_fraction` compare measured alleles at the locus. `locus_cn_total locus_cn_minor` also appear as `chr6p_cn_total chr6p_cn_minor` for compatibility. `allele_copy_number somatic_variants disrupting_svs evidence_note` give conditional dosage and unphased evidence. |
| `cells` | `cell cluster` map barcodes to fixed cluster IDs. |
| `cell_expression`, `cell_markers` | `cluster gene log2_fold` compare pseudobulks. Expression includes `cpm` (counts per million). Markers report up to 25 positively shifted genes. |
| `cell_alleles` | `cluster gene allele count total fraction` describe assigned reads within a locus. Fractions require exactly two measured alleles in that cluster and a positive total. |
| `cell_windows` | `cluster chrom start end genes median_log2_fold` describe relative shifts across consecutive expressed genes. |
| `cell_variants` | `cluster mutation_id covered positive other_covered other_positive enriched` use counts of cells with measured coverage and ALT support inside and outside each group. |
| `cell_membership` | `cell cluster seed_or_recruitment_round marker_fraction supporting_sites` describe expression and variant evidence. Membership is exploratory. |

`tumor_state.yaml` includes the run settings and evidence types, the conditional purity model, CN fit, cluster and RNA summaries, interpreted immune calls and QC. Use the TSVs for individual observations. The Vaxrank export omits inferred genotype decisions and leaves `rna_ntpm` empty because measured bulk TPM has a different meaning. Read the structured notes before interpreting an APM flag.

### Columnar mutation output

Install `flyby[arrow]` for `flyby.mutation_batches(profile)`. It yields typed PyArrow
record batches in the same order as `mutations.tsv` with a stable schema even
when a whole batch lacks RNA or fit evidence. Null counts and measured zeroes
remain distinct. Use `flyby.mutation_table(profile)` for dictionaries.
The default TSV writer streams tuples directly so writing a report needs no Arrow installation.
