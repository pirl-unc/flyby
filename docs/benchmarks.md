# How fast is Flyby?

For blind HLA accuracy, see the [matched DNA and RNA benchmark](hla-assays.md) and [earlier RNA evaluation](hla-benchmark.md).

For current timings, see [0.2.20 performance, inputs and reproduction](performance.md).

## Historical measurements

These are exploratory measurements during development of 0.2.1 on 30 December 2026. Timings include the Python analysis and writing results, excluding interpreter startup, downloading, alignment and preparing inputs. Real sample measurements use existing calls or selected regions. They cannot predict the time to read a full pair of genome BAMs.

## Public cell lines

| Input | Earlier prototype | Revised | What changed |
|---|---:|---:|---|
| HCC1395 WES, 247,600 targets, both VCFs and expression | 23.2 s | 12.2 s cold, 9.0 s repeat | 6,614 segments became 163. HLA-C CN went from 83 to 3. |
| COLO829 WES, 221,602 targets and expression | 15.0 s | 5.5 s cold, 5.3 s repeat | 5,026 segments became 51. |
| COLO829 ONT depth only, 2,776 bins | 0.17 s | 0.16 s | 41 segments and 67% model purity. |
| COLO829 ONT, 41,844 small variants, 100 SV records and depth | 25.0 s | 29.6 s | 36,421 fits after correcting the paired VCF counts. |
| COLO829 tumor and BL RNA, three HLA regions, blind search | 102 and 148 s | 49 and 77 s | Four candidates in each matched the same four DNA assignments. |

The first two rows used a private GCE e2-standard-4 with NumPy and one BLAS thread. RNA used marker scores without Trufflepig. Peak process memory was 356 and 194 MiB respectively. The last three rows used Cloud Build with Python 3.12, NumPy and pysam. Times are single observations unless otherwise specified. The RNA comparison uses successive matching implementations on the same cloud platform. The runs used development snapshots, with different peak memory and startup costs.

HCC1395 autosomal log ratios compared with CNVkit on the same input had length-weighted correlation 0.818, mean absolute difference 0.188 and 89.0% agreement in loss, neutral and gain categories at ±0.25 over 2.60 Gb of intersecting intervals. This measures method agreement. Both depend on the same coverage. The joint HCC1395 purity estimate was 92% (87–100%). COLO829 WES depth gave 68% (58–81%).

For [ONT COLO829](https://epi2me.nanoporetech.com/colo-2024.03/), the benchmark grouped 50 kb mosdepth regions into autosomal 1 Mb medians after excluding normal depth ≤5. It supplied no BAF. Adding somatic calls changed model purity from 67% (63–72%) to 99% (95–100%). This unresolved disagreement matters. The fitted scale can miss whole-genome doubling. The joint model assigned total CN 2 at HLA and 1 at B2M, half the values in a separate comparison with matched DNA evidence. Do not interpret those absolute copy counts as established.

For RNA, the benchmark used indexed HLA-A/B/C slices of SMaHT Kinnex files SMAFI23EHXSO and SMAFIVHPE43Y and IPD 3650. Independent LILAC and T1K DNA assignments had five distinct two-field alleles. The earlier RNA runs returned A*01:01, B*40:02, C*03:04 and C*07:01 and missed B*08:01. In 0.2.14, blind typing of both Kinnex samples also recovered B*08:01, selecting the B*08:01:04 coding sequence. These five candidates agree with the [published consHLA results](https://github.com/CCICB/consHLA/tree/main/sample_output/COLO829_HLA). The timing table above describes the earlier runs. These samples share a donor. The matching heuristic was developed using this example and requires independent evaluation. A single candidate cannot establish homozygosity or allele loss.

## Simulations

Run the scripts in a fresh working directory with Flyby installed and one BLAS thread. [synthetic.py](../benchmarks/synthetic.py) generates 3,000 paired windows on 20 autosomes with 20 known segments, log-depth noise σ=0.035, BAF, depth-100 variants, two CCFs (1 and 0.35) and 3% trace signal in the normal. The run recovered all 20 allele-specific states at all four nonzero fractions. The mean absolute CCF error excludes sites without a fit.

| True purity | Estimated | Fitted / 1,000 | Mean absolute CCF error | Time |
|---:|---:|---:|---:|---:|
| 20% | 20% | 947 | 0.127 | 1.26 s |
| 50% | 50% | 998 | 0.047 | 1.11 s |
| 80% | 79% | 998 | 0.022 | 1.07 s |
| 100% | 99% | 998 | 0.012 | 1.00 s |

The 10,000-variant run at 80% took 8.1 s and 148 MiB peak process memory. The synthetic model deliberately resembles the inference model. More noise, sparse BAF or uncertain multiplicity can greatly change the error.

[controls.py](../benchmarks/controls.py) tests flat diploid profiles with and without BAF, 20 seeds per condition, σ of 0.035, 0.08 and 0.14. The prototype assigned purity in 81 of 120 draws (seeds 3100–3119). Revised code left all 120 independent draws unresolved and labelled them no clear tumor signal (seeds 9100–9119). Separate idealized 1,000-site simulations flagged carryover in 0, 19, 20, 20 and 20 of 20 trials at 0%, 0.5%, 1%, 3% and 5% admixture. Those trials omitted background sequencing error and cannot establish index hopping. Neither test measures clinical performance.

## RNA reference checks in 0.2.4

On the COLO829 r26 gene table (20,464 genes), Flyby compared 142 of 144 Pirlygenes 6.5.3 profiles on shared markers. SKCM ranked first without a hint. The HPA background model assigned 0.36% of RNA to immune cells and 6.32% to stroma, leaving 93.32%. A separate Trufflepig run with an SKCM hint left 93.1% and estimated RNA tumor content at 72.5% with low confidence. The two residuals measure subtraction. They cannot validate RNA purity.

On one Mac, reading the table, ranking profiles and estimating background took 2.0–5.8 seconds on first use in three processes and a median 0.23 seconds across six subsequent calls in one process. These measurements exclude interpreter startup and package import. The optional Trufflepig model was not loaded. Two local joint reruns with saved CN segments took 19 and 26 seconds including report writes. They reproduced the saved CN, SV, clonality, HLA, immune gene and MHC status files byte for byte. Neither run measures fresh depth processing or demonstrates an end-to-end speedup.

With the local reference bundle available, run `python benchmarks/rna_references.py` to reproduce a synthetic retrieval test. It retains each marker with probability 0.75 and mixes cohort, immune and stromal expression with weights 0.75, 0.15 and 0.10. The input profile appeared first for 127 of 144 cohorts and among the first five for 141 of 144. These samples reuse the reference data. The exercise checks ranking under perturbation and gives no estimate of accuracy on independent tumors.

## Checks in 0.2.5

See the [audit and regression index](audit.md) and [RNA validation](rna-validation.md). On the local macOS worker, three warm no-hint calls to `contextualize_rna` on the 20,464-gene COLO829 r26 mapping averaged 0.062 seconds. The first in-process run with supplied HLA counts and report writing took 5.52 seconds. Both timings exclude input TPM parsing and alignment scans.
