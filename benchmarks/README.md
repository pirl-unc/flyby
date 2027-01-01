# Performance checks

Run these from an installed checkout. An editable install of `.[all,dev]` exercises
the optional accelerators. Use the same CPU, thread settings and reference data
for both sides of a comparison. Report system load and cold-start time separately.

See [measured results and limits for 0.2.20](../docs/performance.md).

## Integrated analysis

```sh
export PYTHONPATH="$PWD"
export OMP_NUM_THREADS=4 PARAKEET_NUM_THREADS=4 OPENBLAS_NUM_THREADS=4 VECLIB_MAXIMUM_THREADS=4
python benchmarks/integrated.py --check-targets
python benchmarks/integrated.py --variants 500
python -m benchmarks.variant_io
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
against NumPy with scalar VCF parsing and compares the mutations, per-sample
posteriors, fit diagnostics, report filenames and tabular headers. Omit
`--check-targets` to measure on a different host without enforcing those
times. The check requires five or more repeats and at least 40,000 merged
mutations. The smaller workload is a separate control.

The variant I/O command requires PyArrow. It times decompression, reading,
merging (unique and repeated), constructing tuples or nullable batches, and
writing both TSV formats. The benchmark reads every row back and checks
column order and values, allowing the two boolean spellings. Its standalone
writer timings include construction.

To benchmark real local evidence, pass `--inputs DIR`. Place the matched
`somatic.vcf.gz`, `sv.vcf.gz`, `gene-expression.tsv`, `tumor_state.yaml` and
`hla.tsv` together in that directory. The last two must come from a matching
Flyby run with identifiable CN purity. The local path assumes a single
specimen and uses the supplied segments and typed HLA counts.
No raw alignment I/O or blind typing runs in either integrated workload.

## Offline alignment and depth inputs

Use a new output directory. With the same environment and the BAM and
single-cell extras installed, this builds deterministic target bins,
reference FASTA, VCF sites, barcode list and indexed BAM and CRAM files.
It checks the two formats against primary read counts and each other.
The simulated single alignment is replayed in both roles to exercise paired
access. The full-file scan reads 625 alignments.

```sh
python -m benchmarks.raw_fixture out/inputs
for assay in wes wgs; do
  python benchmarks/depth.py --bins "out/inputs/$assay.json" --assay "$assay" --repeats 5
done
for format in bam cram; do
  file="out/inputs/reads.$format"
  python benchmarks/reads.py "$file" --normal "$file" --reference out/inputs/ref.fa \
    --germline out/inputs/sites.vcf --sites out/inputs/sites.vcf --targets out/inputs/targets.bed \
    --barcodes out/inputs/barcodes.txt --repeats 5
  python benchmarks/reads.py "$file" --reference out/inputs/ref.fa --repeats 5
done
```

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

For a separate timing of the public analysis on matched alignments, add
`--profile-assay wes` (or `wgs` or `panel`). Supply distinct tumor and normal
files, or omit both `--normal` and `--germline` for tumor-only analysis. This
runs before the individual stages. It enables depth, uses `--sites` as the
somatic input, and excludes blind typing, barcodes and report writing. Use
a real somatic call set if interpreting any results.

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

## Independent RNA typing

See [the donor evaluation](../docs/hla-benchmark.md) before interpreting blind calls.
Use a checkout with the BAM extra, samtools with HTTPS support and enough room
for the public slices. The download stage uses EBI indexed regions and the
Flyby reference cache. Rerun preparation after any failed transfer. A cached
BAM must match its source file's mapped count in [the manifest](geuvadis.tsv).
Run the evaluation commands offline after preparation.

```sh
export PYTHONPATH="$PWD"
python benchmarks/donors.py out/geuvadis --split held-out --prepare --common
python benchmarks/donors.py out/geuvadis --split held-out
python benchmarks/donors.py out/geuvadis --split held-out --common
```

Use `--split development` for the first four eligible donors in each group.
The common-panel option builds a separate reference for comparison. It never
loads the expected alleles into the matching or counting path. The 0.2.21
full-panel comparison uses the same manifest as 0.2.20. Run the commands on
each tag with the same input directory to reproduce the comparison.

The following offline checks use the full and common reference FASTAs created
by `--prepare --common`. They generate reads from a common allele and a family
with one coding template outside the common set. Each search sees the full
locus. The first seed was used during development and the second after the
scorer was fixed. These controls do not read donor BAMs or DNA labels.

```sh
python -m benchmarks.hla_challenge out/geuvadis --seed 433
python -m benchmarks.hla_challenge out/geuvadis --seed 8761
```

For single-locus performance, choose the independent pair only for the
counting stage. The blind stage always sees the entire requested locus.

```sh
python benchmarks/hla.py out/geuvadis/NA18505.bam out/geuvadis/hla_nuc.fasta --build GRCh37 --rna --alleles 'B*15:03' 'B*53:01'
PARAKEET_DEVICE_FALLBACK=error FLYBY_TEST_METAL=1 ./test.sh tests/test_hla_fast.py
```

The short-read timing example needs the development inputs. Use
`--backend parakeet:mps` on a supported Mac to time the Metal path. Add
`--reference` for CRAM. The benchmark checks each assignment including
unassigned reads against the Python counter outside the timed loop.

## Matched WES, WGS and RNA

See the [assay report](../docs/hla-assays.md) for cohort selection, truth
sources, caveats and timings. The [manifest](hla_assays.tsv) fixes the
same 12 donors across the three assays, plus four libraries
from one HG002 donor. You need the BAM extra, samtools with HTTPS support
and the indexed GRCh38 full analysis set plus decoy HLA FASTA used in the
1000 Genomes high coverage CRAMs. Set `REF` to that FASTA. Preparation
uses indexed requests and requires the expected mapped counts. Use a new
output directory if previous local slices came from another source.

```sh
export PYTHONPATH="$PWD"
export OMP_NUM_THREADS=4 PARAKEET_NUM_THREADS=4 OPENBLAS_NUM_THREADS=4 VECLIB_MAXIMUM_THREADS=4
python benchmarks/hla_assays.py out/assays --prepare --reference "$REF"
python benchmarks/hla_assays.py out/assays
```

Evaluation runs offline. To measure the old version with the same scripts
and input files, run these commands from the 0.2.22 checkout. The first
line of output should identify Flyby 0.2.21.

```sh
mkdir -p out/assays/baseline
git archive v0.2.21 flyby | tar xf - -C out/assays/baseline
PYTHONPATH="$PWD/out/assays/baseline:$PWD" python benchmarks/hla_assays.py out/assays
```

To run the **simulated** long-read capture challenge, use the common-only
FASTA from the [RNA preparation](#independent-rna-typing) with the same
IPD release. Only the simulation uses the catalog to choose template pairs.
Both callers always receive the full genomic panel.

```sh
cp out/geuvadis/common.fa out/assays/common.fa
python benchmarks/hla_capture.py out/assays --seed 1741 --pairs 6
PYTHONPATH="$PWD/out/assays/baseline:$PWD" python benchmarks/hla_capture.py out/assays --seed 1741 --pairs 6
```

For one DNA locus, use a genomic FASTA and `--genomic`. For RNA, use a
coding FASTA and `--rna`. The two flags are mutually exclusive.

```sh
python benchmarks/hla.py out/assays/HG002-hifi.bam out/assays/hla_gen.fasta --genomic
python benchmarks/hla.py out/assays/NA11995-rna.bam out/assays/hla_nuc.fasta --rna --build GRCh37
```
