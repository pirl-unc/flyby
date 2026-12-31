# RNA references and validation in 0.2.5

These checks use cultured human cell lines and simulated RNA mixtures. They do not validate patient tumor purity, tissue of origin, treatment decisions or performance in FFPE tissue.

## Three separate lineage signals

The marker panel shows expressed genes. [Cohort similarity](technical-report.md#interpretation) ranks 144 tumor reference profiles. A separate model compares the specimen with 18 broad cell-line lineages. A supplied cancer type does not change these scores.

For the cohort check, `benchmarks/check_lineage.py` maps the top reference codes to broad tissues and compares them with independent annotations on HPA cell lines. It excludes the two demonstration donors and labels outside the mapping. Unmapped predictions count as misses. This checks transfer from cohort medians to cell lines. Related reference cohorts can share samples.

| Original score rule | Lines | First tissue matched | Match in first five |
|---|---:|---:|---:|
| Leading | 180 | 146 (81%) | 164 |
| Close | 342 | 199 (58%) | 269 |
| Weak | 344 | 104 (30%) | 168 |

The rule separates groups with different success rates. It does not supply a probability for an individual specimen. Even 34 leading hits missed.

The cell-line model fits one indicator per lineage with ridge regression on 364 log2(TPM + 1) markers. The penalty is 500 with an unpenalized intercept. Only labels with at least ten lines enter the fit. Scores are unbounded. The report lists the five largest positive gene contributions. Ranking needs at least 50 positive markers and 95% panel coverage, relaxed to 50% for transcriptome tables with at least 10,000 genes. Absent genes in these tables are treated as zero for this model. This assumption can bias results from filtered tables.

In five folds grouped by donor, 627 of 834 lines (75%) matched the first label and 733 (88%) matched one of the first three. Those lines represent 812 donors. These are pooled results and common labels contribute more. The released model refits these folds together. The demonstration donors were excluded from training, including other lines with the same DepMap PatientID.

## Conditional tumor RNA fraction

For solid tumors the model asks how much RNA would come from malignant cells **if the remaining RNA came from the reference immune and stromal cell types**. This excludes normal epithelium and other unmodeled tissues. It does not measure tumor cell fraction.

1. Select markers whose peak among 13 HPA background cell types reaches 30 TPM and exceeds four times the 95th percentile across the solid cell lines. Exclude lymphoid, myeloid, bone and soft tissue lines.
2. Sum marker TPM weighted by the smaller of 1 and 2,000 divided by the peak. This limits the influence of abundant genes. The released projection uses 2,606 genes.
3. Call the median weighted sum in malignant lines T, the median across background profiles B, and the observed value S. Interpolate `(B - S) / (B - T)`. Omit outliers beyond the modeled range by more than the error allowance. Bound the remaining estimates to [0, 1].

Flyby requires at least 10,000 supplied genes, total TPM from 850,000 to 1,150,000, 70% marker coverage and variable measurements. Unlisted markers contribute zero. The ranking must have usable cohort matches and a recognized supplied or leading type. Both backgrounds must be eligible. Hematologic and sarcoma signals can preclude estimation. The residual from independent background subtraction includes unmodeled expression and is reported separately.

For each of five donor folds we left one background cell type out at a time and reselected markers. We mixed each held-out solid line with that background at tumor RNA fractions of 0, 25, 50, 75 and 100%. The 44,720 combinations reuse 688 lines and 13 backgrounds. They are dependent, particularly at the pure endpoints. Mean absolute error was 6.7 percentage points and the 90th percentile was 17.6 points. The displayed range adds and subtracts that percentile. This is a development benchmark used during method selection. The range has no clinical coverage guarantee. The benchmark omits sequencing noise, RNA degradation and library shifts.

## Public cell-line checks

| Library | Cell-line lead | Tumor references | RNA estimate |
|---|---|---|---|
| COLO829 short reads | Skin | SKCM leading | 95% |
| COLO829 r26 | Skin | SKCM leading | 75% |
| HCC1395 Kallisto | Breast | Weak, ADCC then BRCA_Basal and BRCA_TNBC | Withheld without a hint, 79% with BRCA |

The COLO829 estimates differ by 20 points. The r26 range misses 100% despite the known cell-line origin. This illustrates why RNA estimates stay low confidence and are excluded from automatic DNA fitting. The HCC1395 cell-line match is supported by TRPS1, KRT5, KRT6B, XBP1 and CDK4. The cohort evidence remains ambiguous.

COLO829 C*03:04 comprised 27.0% of assigned reads against C*07:06 in SRR8615617 and 73.2% in SMAFI23EHXSO. A separate check restricted to symmetric, panel-unique 21-mers around 11 isolated differences in IPD 3650 found reversals at every position. Counting each fragment once and discarding conflicting assignments gave 5,651 versus 14,801 and 4,136 versus 1,514. Sites on the same fragment are correlated. This rules out a single discordant marker as the sole explanation. Library, specimen, mapping and reference effects remain possible. [Compare libraries](reference.md#comparing-rna-libraries) to preserve the disagreement.

## Reproduction and attribution

The compact NumPy archive contains derived gene-level reference summaries and model coefficients. It contains no individual cell-line profiles, donor IDs, reads or alignments.

- [Human Protein Atlas v23 cell line RNA](https://v23.proteinatlas.org/download/rna_celline.tsv.zip), TPM column, and HPA single-cell type expression via Pirlygenes. See the [Human Protein Atlas attribution and license](https://www.proteinatlas.org/about/licence).
- [DepMap Public 24Q4](https://depmap.org/portal/data_page/?tab=allData) Model.csv for donor grouping. OncoRef 1.67.38 supplies cell-line IDs, OncoTree labels and the cancer family registry.
- [Pirlygenes](https://github.com/pirl-unc/pirlygenes) 6.5.3 supplies marker panels, the aggregate cohort matrix, ESTIMATE signatures and HPA background profiles.

To rebuild, use an environment with these versions, PyArrow and the local Pirlygenes bundle. Set `SOURCES` to the OncoRef sources directory containing `hpa_cell_line_rna/v23/rna_celline.tsv` and `depmap_model_metadata/24Q4/Model.csv`. Set `REGISTRY` to OncoRef's `data/species/human/cell-lines.csv`. Run from the repository with the checkout installed in editable mode.

```sh
python benchmarks/build_rna.py "$SOURCES" "$REGISTRY"
python benchmarks/check_lineage.py "$SOURCES" "$REGISTRY"
```
