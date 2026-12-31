# Flyby 0.2.20 performance

The default analysis ran in **0.498 seconds** and the full set of reports
brought the total to **0.910 seconds** on a generated 42,426-variant workload.
Both warm medians met the one and two second targets. This test starts with
precomputed evidence. A fresh process, raw alignments and blind HLA typing
have different costs.

Use the [benchmark commands](../benchmarks/README.md) to reproduce these
tests. The machine was a 10-core Apple M1 Pro, macOS 26.5 arm64, Python
3.12.6, NumPy 2.5.5, Parakeet 2.2.0 OpenMP and PyArrow 27.0.0. OpenMP,
Parakeet, Accelerate and OpenBLAS thread limits were four. Times exclude
interpreter startup, imports and fixture generation. Each median covers
five calls in the same process after the first invocation. Filesystem
caches were left enabled. Peak RSS includes validation where applicable.

## Integrated analysis

The generated single-sample gzip VCF contains 42,426 passing SNVs. The run
also has 163 supplied structural variants, 22 supplied CN segments, 20,464
expression entries and HLA counts. All 41,653 eligible mutations entered the
fit with default grid, restarts, seed and convergence criteria. The first
call with reports took 2.766 s. Peak RSS was 358.2 MiB. Each report run
used a fresh directory. We timed independent calls without output, so the
analysis time does not depend on subtracting two measurements.

| Stage | Median ms | Warm range ms |
|---|---:|---:|
| Ingest calls including merge | 129.65 | 129.18–132.58 |
| Merge alone | 8.90 | 8.67–9.26 |
| Annotate supplied SVs | 1.84 | 1.83–1.84 |
| RNA context | 12.85 | 12.77–13.07 |
| Supplied CN and purity | 11.58 | 11.19–11.70 |
| Prepare and fit mutations | 317.45 | 312.52–320.17 |
| Construct eligible rows alone | 67.42 | 67.00–68.10 |
| Fit alone | 248.33 | 242.51–250.97 |
| Profile supplied HLA counts | 16.45 | 16.28–16.83 |
| **Analysis** | **498.05** | **490.63–498.44** |
| Write reports alone | 429.48 | 428.83–435.72 |
| **Analysis including reports** | **909.93** | **906.61–922.85** |

Nested stages overlap. A 500-variant control fitted 488, took 2.108 s on
the first full call and 72.12 / 175.31 ms warm without / with reports.
Peak RSS was 241.8 MiB. These generated workloads differ from historical
COLO829 measurements in allele distribution, CN and file formats.

The reference run disables batched parsing and uses NumPy. We require
identical mutation and posterior records (including sample, cluster, CCF,
uncertainty and assignment probability), convergence, iteration count, fit
health, cluster count, file lists and TSV headers. ELBO tolerance is 1e-4
absolute plus 1e-10 relative. Both implementations warned about low median
assignment probability (0.4658). Equal results and fast execution give no
assurance that the simulated clusters are well separated.

### Where the fit spends time

A separate in-process timing of the fit on the same rows took 932 ms on
first OpenMP use and 206 ms warm, with a peak of 160 MiB through that stage.
The NumPy fit took 220 ms first and 219 ms warm. In a diagnostic run with
timers inside the loops, CN lookup took 5.5 ms, indexing 14.7 ms, grouping
and array preparation 15.7 ms, likelihoods 15.9 ms (7.2, 5.9 and 2.7 ms
at multiplicities 1–3), the five restarts 95.2 ms and posterior assembly
63.2 ms. Within restarts, the updates used 64.5 ms and ELBO evaluation
1.9 ms. NumPy likelihoods alone took 62.1 ms. Allocation and collection
vary across processes, so these timings are diagnostic.

There were 4,206 distinct exact count, copy number and purity combinations.
Stable dictionary grouping took 9.9 ms. A prototype using structured
int64 and float64 columns took 10.0 ms to construct and 26.8 ms for NumPy
unique and restoring first-occurrence order. It produced the same inverse
map. We kept the faster grouping, using compact float64 arrays in the fit
and retaining the public records for merging and reporting. Grouping only
applies to single-sample data. Tests compare with the ungrouped fit and
cover reversed sparse input, missing samples and high copy number.

## Variant I/O

The [standalone comparison](../benchmarks/variant_io.py) peaked at 305.6 MiB,
including both reference and test records and readback of both outputs.
Inflating the gzip alone took 1.14 ms. The simple single-sample AD path
parses count pairs in batches of 4,096. Annotated, incomplete and complex
records still use the general parser. These data measure the simple path.

| Operation | First ms | Median ms | Rows/s |
|---|---:|---:|---:|
| Scalar, plain VCF | 265.28 | 260.14 | 163,091 |
| Batched, plain VCF | 134.44 | 136.61 | 310,573 |
| Batched, gzip VCF | 121.96 | 146.01 | 290,572 |
| Merge unique records | 8.90 | 8.52 | 4,978,920 |
| Merge two equivalent call sets | 26.63 | 26.83 | 3,162,658 |
| Construct report tuples | 102.51 | 104.61 | 405,569 |
| Construct nullable batches | 130.06 | 129.10 | 328,635 |
| Buffered TSV including construction | 229.26 | 229.70 | 184,704 |
| Arrow TSV including construction | 162.23 | 162.62 | 260,898 |

As a diagnostic, adding one missense ANN entry to every record sent all
42,426 through the general parser. Under cProfile, FORMAT count extraction
accounted for 294 ms of 1,060 ms, annotation extraction for 193 ms,
record validation and normalization for 94 ms and INFO parsing for 27 ms.
Chromosome normalization needed only 22 cache misses. These instrumented
times include profiling overhead.

Replaying the same calls previously cost 243 ms to merge. Equal rows can
skip rebuilding the record when their effects need no sorting or deduplication.
Conflicting measurements at a given depth remain errors even after a deeper
observation wins. The tests also cover allele-specific CSQ and ANN fields,
empty samples, missing counts, measured zero and RNA-only observations.

Both writers round-tripped all 28 fields in order. Arrow used batches of
8,192 and wrote 6,323,752 bytes. The buffered writer wrote 5,793,998 bytes
and remains the default to preserve quoting and boolean spelling without
requiring PyArrow. The tests include a header-only file and quoted data.

## Depth to copy number

The two generated datasets use 22 autosomes and include zero normal depth,
missing BAF and GC variation. All 66 segments per dataset, breakpoints,
allele-specific calls, purity, ploidy and whole-genome doubling status
matched across NumPy and OpenMP and against the previous grouping.
Autosomes can go directly from sorted chromosome groups to pooling.
Sex chromosomes retain separate PAR blocks and overlap checks.

| Workload | JSON load | First OpenMP | Load + first | Earlier warm | New warm | Peak MiB |
|---|---:|---:|---:|---:|---:|---:|
| 247,600 exome targets | 552 ms | 846 ms | 1,397 ms | 390.47 ms | 336.49 ms | 378.0 |
| 3,000 genome bins | 6.4 ms | 466 ms | 473 ms | 7.40 ms | 6.81 ms | 155.5 |

The NumPy check precedes the first accelerated call. Warm exome medians
were 30.8 ms for sex inference, 61.9 ms for normalization, 45.7 ms for
pooling, 2.50 ms for segmentation and 0.83 ms for the compiled grid.
The corresponding genome stages used 0.38, 0.90, 0, 2.51 and 0.78 ms.
Additional time goes to validation, filtering, sorting and aggregation.

An instrumented run with two SV hints per autosome spent 33.5 / 0.36 ms
on depth array extraction, 4.1 / 0.13 ms on scaling and 24.6 / 0.38 ms on
GC correction (exome / genome). Breakpoint preparation used 0.18 / 0.07 ms,
purity and ploidy 1.06 / 0.91 ms and segment construction 0.21 / 0.18 ms.
Supplying completed segments bypasses this profiling path.

## Indexed alignments and full-file controls

For a larger raw I/O check, we extracted the public HCC1395 tumor and
normal WES alignments on GRCh38 chr6 from 29,000,001 through 32,000,000.
We used samtools 1.21 to index BAM and re-encode CRAM with the same
GRCh38 full analysis set plus decoys and HLA reference. The first eligible
tumor read at least 500 bases after the previous selected start defined
each 100-base target (mapping quality ≥20, flag mask 0xF04 excluded).
We queried the base 40 bases into each target with an arbitrary alternative
for timing. These are 3,726 test positions, with no truth labels.

| Separate stage | BAM first / warm s | CRAM first / warm s | BAM / CRAM requests |
|---|---:|---:|---:|
| Prefix QC | 0.272 / 0.258 | 0.309 / 0.293 | 1 / 1 sequential |
| Tumor target depth | 0.947 / 0.955 | 1.122 / 1.134 | 652 / 31 fetches |
| Tumor site counts | 1.150 / 1.123 | 1.479 / 1.458 | 282 / 31 pileups |
| Paired germline evidence | 1.567 / 1.557 | 2.182 / 2.202 | 564 / 62 pileups |

Peak RSS for the individual stage benchmark was 70.2 / 258.7 MiB. Depth
processed 12,422,096 aligned target bases at 13.00 / 10.96 million bases
per second. Each stage opens one alignment per sample. The counts refer to
htslib calls. Only the target bases contribute to throughput. Intervening
decoded reads and implicit physical seeks are not counted.

CRAM depth previously needed 652 fetches and 5.250 s warm. CRAM site counts
needed 282 pileups and 3.077 s. Paired germline evaluation took 5.546 s.
Wider windows avoid decoding the same CRAM slices over and over. The
new limits are 100 kb span and 10 kb gaps for CRAM, with up to 1,024
depth targets per window. BAM pileups keep a 10 kb span. Target depths
and pileup counts for both specimens agreed exactly with 0.2.19 BAM.

Using the same test sites in `flyby.run` with `scan_depth=True` and blind
typing disabled produced identical mutation records, site bias metrics,
purity, CN segments and clonality records across formats. This includes
unresolved results. The paired run reused the arbitrary sites as germline
queries to exercise the extra passes. These times exclude report writing.

| Input | First / warm s | Opens | Fetches | Pileups | Peak MiB |
|---|---:|---:|---:|---:|---:|
| Tumor BAM | 2.594 / 2.353 | 3 | 652 | 282 | 131 |
| Tumor CRAM | 3.123 / 2.895 | 3 | 31 | 31 | 315 |
| Paired BAM | 5.496 / 5.001 | 8 | 1,304 | 1,128 | 178 |
| Paired CRAM | 7.081 / 6.588 | 8 | 62 | 124 | 369 |

Each sample still has a bounded QC pass, depth fetches and site pileups.
Germline evidence adds its own pileups. The consumers have different filters
and can request different sites. No HLA extraction time is included here.
See [separate HLA accuracy and timing results](hla-benchmark.md).

The offline fixture has 625 reads and 30,000 aligned primary bases in the
requested intervals. Full-file depth took 0.44 / 0.77 ms on first call
and 0.37 / 0.66 ms warm (BAM / CRAM). The 25-target panel took 0.42 /
0.76 ms warm with one fetch. Cell discovery took 70.3 / 75.6 ms with 25
pileups. Peak RSS was 46–49 MiB. The simulation checks per-cell agreement
and known primary counts. Neither this tiny full file nor the 3 Mb slice
estimates the cost of scanning a whole human genome.
