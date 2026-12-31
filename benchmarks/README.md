# Performance checks

Run these from an installed checkout. An editable install of `.[all,dev]` exercises
the optional accelerators. Use the same CPU, thread settings and reference data
for both sides of a comparison. Report system load and cold-start time separately.

## Integrated analysis

```sh
OMP_NUM_THREADS=4 PARAKEET_NUM_THREADS=4 OPENBLAS_NUM_THREADS=4 VECLIB_MAXIMUM_THREADS=4 python benchmarks/integrated.py
```

The default workload has 42,426 generated SNVs in a gzipped VCF, 163 supplied
SVs, 22 supplied CN segments, HLA counts and 20,464 expression entries. These
synthetic values exercise data handling and fitting, not biological accuracy.
No human sequence files or reference downloads are needed. Use an otherwise
idle host. The targets for the warm medians are under one second for a direct
analysis call and under two seconds including reports. Every timed report
uses a fresh temporary directory. The script prints the first full call,
five warm repeats summarized by median and range, nested stage times, the
actual fit backend and process peak RSS including validation. The fit stage
is included in mutation processing. The script checks the default backend
against NumPy and compares report filenames and tabular headers.

To benchmark real local evidence, pass `--inputs DIR`. Place the matched
`somatic.vcf.gz`, `sv.vcf.gz`, `gene-expression.tsv`, `tumor_state.yaml` and
`hla.tsv` together in that directory. The last two must come from a matching
Flyby run with identifiable CN purity. The local path assumes a single
specimen and uses the supplied segments and typed HLA counts.
No raw alignment I/O or blind typing runs in either integrated workload.

## Separate measurements

```sh
python benchmarks/hla.py indexed.bam hla_nuc.fasta.gz --gene HLA-B
python benchmarks/depth.py --bins paired.json --assay wes
python benchmarks/depth.py --tumor tumor.cram --normal normal.cram --reference genome.fa --targets targets.bed
```

Use assay-appropriate references. The HLA script times local FASTA parsing,
indexed read extraction, inference and counting separately and checks typed
counts against the Python reference. Use `--memory` in a separate run since
allocation tracing changes timings. The depth script reports load time,
selected preprocessing stages and total CN timing and checks against NumPy.
Label targeted scans, small slices and whole genomes separately.

For per-stage I/O counts, run `python benchmarks/reads.py indexed.bam --targets intervals.bed --sites sites.vcf.gz`.
Use `--reference` for CRAM, `--normal` with `--germline` for BAF, or a text
file of cell barcodes via `--barcodes` with a FASTA reference for single-cell
discovery. Omitting targets runs depth over the whole alignment. The script
counts htslib fetch and pileup requests, not physical disk seeks. Use the HLA
benchmark separately to isolate locus extraction and typing.

## Simulated correctness checks

Install the BAM, RNA and single-cell extras. The optional Parakeet extra
exercises the compiled path. This command creates all fixtures in temporary
directories. It exits on the first failed assertion and prints the seed.

```sh
python benchmarks/check_synthetic.py --seeds 24
```

CI runs the first four seeds on Python 3.12. The default local run uses 12.
Each group of four covers 20%, 40%, 65% and 90% purity. Each specimen has
ten chromosomes with known major/minor states and two cancer cell fractions
(35% and 100%). The script reports the purity error and mean absolute CCF
error over fitted mutations. It compares NumPy against the automatic backend
with coverage bins in reverse order. Thresholds guard this particular fixture.

Other checks cover BAM and CRAM depth and pileups against known primary
reads, FASTQ marker detection on both strands, blind HLA template selection,
allele counts, shuffled sparse vs dense cells, mixed SV and SNV records,
compressed screen reuse, mutations.tsv and the Vaxrank allele export.

The RNA check replays each bundled cohort center and exact mixtures of the
two background templates. A match tests internal consistency. Estimating
accuracy on independent samples requires separate data.
