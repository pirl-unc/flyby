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

## Matched caller comparisons

Use a checkout with the BAM extra. Prepare the 12 existing matched donors via the
previous instructions, or run the following commands for WES alone. These use
primary reads in the same indexed intervals. FASTQ extraction separates mates.
Flyby 0.2.24 uses pairing information in exome BAMs. See the
[comparison and pairing experiment](../docs/hla-wes.md) for the effect. Whole-file benchmarks with each tool's
native extraction and paired ends are a separate experiment.

```sh
export PYTHONPATH="$PWD"
python -m benchmarks.hla_compare prepare out/assays
python -m benchmarks.hla_compare extract out/assays out/reads
python -m benchmarks.hla_compare call out/assays out/flyby
python -m benchmarks.hla_compare score out/assays out/flyby
```

Use a fresh output directory for every caller and version. Calls and FASTQ
extraction never read the truth table. The caller receives a BAM and reference.
Flyby saves calls, warnings, version and seconds per donor. Times include initial
panel loading on the first call. Use the same thread budget and cache state for
speed comparisons. Keep raw logs and native predictions outside source control.

Use [T1K 1.0.10](https://github.com/mourisl/T1K/tree/v1.0.10) with the
[IPD 3650 DAT](https://github.com/ANHIG/IMGTHLA/tree/3650) unzipped and
`perl "$T1K/t1k-build.pl" -o ipd3650 -d hla.dat`. Use
[OptiType](https://github.com/FRED-2/OptiType) 1.5.0 with its bundled references,
RazerS3 and GLPK in a separate environment. Set T1K to the compiled checkout
and OPT to the absolute optitype executable. Include its directory on PATH
for dependencies. From the Flyby checkout run the following loop in a shell
with error checking enabled. Save the complete external results.

```sh
set -e
mkdir -p out/t1k out/optitype
for input in out/reads/*-wes.fq; do
    id=$(basename "$input" .fq)
    perl "$T1K/run-t1k" -u "$input" --preset hla -t 4 -f ipd3650/ipd3650_dna_seq.fa \
        --skipPostAnalysis -o "$id" --od out/t1k
    cp "out/t1k/${id}_genotype.tsv" "out/t1k/$id.tsv"
    env -u PYTHONPATH "$OPT" run --dna -i "$input" -o "out/optitype/$id" -p "$id" --threads 2
    cp "out/optitype/$id/${id}_result.tsv" "out/optitype/$id.tsv"
done
python -m benchmarks.hla_compare score out/assays out/t1k --caller t1k
python -m benchmarks.hla_compare score out/assays out/optitype --caller optitype
```

The scorer uses distinct two-field A, B and C names. It counts OptiType's first
solution and T1K primary slots with positive quality. Alternatives resolving to
the same name count once. Ambiguous slots remain unresolved in the strict
metrics. Compatibility tests whether one choice per slot could yield the
exact set. A singleton at an expected heterozygote remains partial. A correct
singleton set cannot demonstrate homozygosity. Missing or malformed outputs
contribute no matches, retain their expected denominators and cause a nonzero
exit after the summary. Compare complete donors and empty loci alongside recall.

### Reserved exomes

Include `--split evaluation` or `--split challenge` on every prepare, call,
extract and score command to select the corresponding rows of the
[exome manifest](hla_exomes.tsv). Use only the matched split for development.
The evaluation set contains 24 CHB/JPT and eight YRI donors from the
[2014 HLA label table](https://pubmed.ncbi.nlm.nih.gov/24988075/).
We required phase 3 high-coverage availability, resolved class I two-field
labels and membership in the [1000 Genomes pedigree](https://1000genomes.s3.amazonaws.com/technical/working/20130606_sample_info/20130606_g1k.ped).
We excluded pedigree families in the two earlier manifests, the HPRC release
2 sequencing summary and the ONT direct RNA study PRJEB76585. We sorted
eligible IDs in each group by SHA-256 of `flyby-23-` followed by the ID and
kept one per listed family. This controls documented family IDs only.

Five additional eligible donors carry at least one allele outside the worldwide
[CIWD common subset](https://github.com/nmdp-bioinformatics/CIWD/tree/3c12d4f884219ba6fb77b93a43b65492e3a6ee35).
Report this enriched challenge separately. Membership outside the subset does
not establish a numerical frequency. Neither set represents a random population.
Freeze code and thresholds before viewing scores. Further tuning requires new
donors. For a baseline run with an older package, put the archived source ahead
of this checkout in PYTHONPATH and run `python benchmarks/hla_compare.py`.

## Ranked class I validation

Use the [frozen manifest](hla_validation.tsv) and [results](../docs/hla-ranking.md).
The new exome sets exclude families in prior Flyby cohorts and reserve
candidate HPRC and ONT direct RNA families as in the earlier exome selection.
Order remaining donors with resolved labels and high-coverage availability
by SHA-256 of `flyby-23-` plus ID, take one per documented family, and
alternate calibration and evaluation. The additional long-read cohorts
use indexed [public GRCh38 read alignments](https://1000g-ont.s3.amazonaws.com/index.html)
from the 1KGP PacBio WGS and ONT collections. Allow at least one independently
resolvable locus, excluding previously exposed families and the calibration
split. GM and NA identifiers use the same numeric Coriell sample ID.
Keep a shared evaluation donor in the same split. The enriched group uses
the remaining labeled non-common alleles with accessible phase 3 exomes.
Four other candidates lacked a mapped exome in that collection.

From a checkout with samtools and the BAM extra, prepare public HLA slices.
The caller never opens the label or CIWD files. Scoring fails on missing
outputs. Reuse data across models and provide fresh call directories.

```sh
set -e
data=out/validation
for split in calibration evaluation uncommon long; do
    python -m benchmarks.hla_validation prepare "$data" --split "$split"
    python -m benchmarks.hla_validation call "$data" out/base --split "$split"
done
python -m benchmarks.hla_validation fit "$data" out/base --split calibration >out/reliability.json
python -m benchmarks.hla_validation score "$data" out/base --split evaluation --calibration out/reliability.json
python -m benchmarks.hla_validation score "$data" out/base --split uncommon
for platform in hifi ont; do
    python -m benchmarks.hla_validation score "$data" out/base --split long --platform "$platform"
done
python -m benchmarks.hla_validation call "$data" out/rescue --split evaluation --rescue
python -m benchmarks.hla_validation score "$data" out/rescue --split evaluation
```

## Independent HLA-B word-length test

Start with the `out/validation` data directory from ranked validation.
Use the [60-donor manifest](hla_b.tsv). It has one donor per family and
no families from the previously tested exomes, long reads or matched
cohorts. We required resolvable two-field HLA-B labels, phase 3 coverage
and a documented pedigree. We sorted available samples by SHA-256 of
`flyby-26-` followed by the sample ID. Other loci may lack labels.

```sh
python -m benchmarks.hla_b prepare out/validation out/b-comparison
python -m benchmarks.hla_b call out/validation out/b-comparison
python -m benchmarks.hla_b score out/validation out/b-comparison
```

This experiment runs all three lengths so that results from each can
be compared on identical fragments. The 15- and 31-base arms return no
call if linked scoring is unavailable. The 21-base arm uses standard
discovery including its sparse fallback. See [results](../docs/hla-ranking.md#hla-b-using-alternative-word-lengths).

## Joint HLA checks

Prepare matched WGS, WES and RNA slices with genomic and coding FASTAs
as above. The [comparison](../docs/joint-hla.md) tests the scoring function
on known links without running patient QC. Independent full alignments
are required for identity checks. The rare stress test uses the same
FASTA files and the pinned CIWD table from ranked validation.

```sh
python -m benchmarks.hla_joint call out/assays out/matched-ranks
python -m benchmarks.hla_joint score out/assays out/matched-ranks
python -m benchmarks.hla_rare out/assays out/validation/ciwd.csv --seed 769 --pairs 10
```

The simulation samples 10 distinct worldwide R and C two-field names per
gene from the [CIWD table](https://github.com/nmdp-bioinformatics/CIWD/tree/3c12d4f884219ba6fb77b93a43b65492e3a6ee35)
and chooses a matching full-length template for each. It simulates three
libraries for each pair using one normal exome, tumor genomic reads and
unequal RNA abundance. Both DNA libraries have balanced alleles. There is
no simulated clonal loss, mapping bias, sample mixture or relatedness.
The same source sequences remain in the full reference. These are
software checks, not independent sequencing data.

| Input | R name recovered | C name recovered | Both exact |
|---|---:|---:|---:|
| WES, 300 error-free 2×100 fragments per allele near coding anchors | 30/30 | 30/30 | 30/30 |
| Genomic, 500 single 100-base reads per allele | 22/30 | 28/30 | 22/30 |
| RNA, 200 R and 600 C reads | 23/30 | 30/30 | 23/30 |
| Combination anchored at WES | 30/30 | 30/30 | 30/30 |
| 40 long capture reads per allele, 0.1% simulated error | 30/30 | 30/30 | 30/30 |
| 40 long capture reads per allele, 5% simulated error | 29/30 | 30/30 | 29/30 |

Short genomic and RNA reads have a 20% chance of one substitution per
read. Long reads use the [capture simulator](hla_capture.py) and remain
separate from combination. These error settings are not platform models.
The combination retained an already correct WES anchor. This result alone
cannot establish a benefit over normal DNA.

## Selective realignment and ONT comparisons

See [results and limitations](../docs/evidence-cycle.md#results-in-0229).
Use a checkout with samtools, `flyby[realign]`, the GRCh38 full analysis
reference and a new output directory per call step. The comparison uses
the same independent [1000 Genomes typing](https://doi.org/10.1371/journal.pone.0097282)
and IPD 3.65.0 as ranked validation. No typing file is opened during calls.

**HLA-B.** For the [55 additional exomes](hla_realign.tsv), exclude
documented families from geuvadis, hla_assays, hla_exomes, hla_validation
and hla_b. Require a resolved B label, pedigree entry and high-coverage
genome availability, then retain one per family ordered by SHA-256 of
`flyby-29` plus donor ID. Use the phase 3 exome alignment. Add
`--development` to all three steps with a different output directory
to repeat the comparison on the earlier 156 exomes.

```sh
data=out/validation
python -m benchmarks.hla_realign prepare "$data" out/check-b
python -m benchmarks.hla_realign call "$data" out/check-b
python -m benchmarks.hla_realign score "$data" out/check-b
```

**ONT.** Use the [Vienna collection](https://ftp.1000genomes.ebi.ac.uk/vol1/ftp/data_collections/1KG_ONT_VIENNA/),
described by [Schloissnig, Pani et al.](https://doi.org/10.1038/s41586-025-09290-7)
and in the [project preprint](https://doi.org/10.1101/2024.04.18.590093).
The [45-donor set](hla_vienna.tsv) excludes the earlier families and
the 55 new exomes. Require at least one labeled locus and take the first
eligible donor per family in lexical order. The [matched set](hla_vienna_matched.tsv)
instead requires a prior exome and excludes previous long-read donors.
The paired benchmark reuses registered exomes with known donor IDs. It
calls the joint decision function directly. The `without_platform` arm masks the ONT
platform to disable the platform-specific branch. For the historical
combination rule use commit `ce49d47`.
The reported gains and losses use ONT alone as the comparator.

```sh
data=out/validation
ref=/path/to/GRCh38_full_analysis_set_plus_decoy_hla.fa
python -m benchmarks.hla_validation prepare "$data" --split vienna --reference "$ref"
python -m benchmarks.hla_validation call "$data" out/vienna --split vienna
python -m benchmarks.hla_validation score "$data" out/vienna --split vienna
python -m benchmarks.hla_ont prepare "$data" out/paired --reference "$ref"
python -m benchmarks.hla_ont call "$data" out/paired
python -m benchmarks.hla_ont score "$data" out/paired
```

**Patient screening.** Run the following with no read files to reproduce
the count-level DNA mixture experiment. The denominator includes samples
that never reach the numerical fit.

```sh
python -m benchmarks.mixtures --sites 500 --depth 40 --repeats 500 --seed 250126
```

## Matched genomic libraries

Use `samtools`, an editable checkout with `.[realign]`, the GRCh38 full
analysis set plus decoy HLA and the [registered slices](hla_multimodal.tsv).
Keep the prediction directory separate for each version. Use the same
IPD 3.65.0 genomic reference, typing table and CIWD catalog throughout.
The examples use a local reference and two cached public tables. The
prepare step reads indexed intervals over the network. Calling is offline
and never opens the labels.

```sh
data=out/multimodal
ref=/path/to/GRCh38_full_analysis_set_plus_decoy_hla.fa
python - <<'PY'
from pathlib import Path
import datacache
from benchmarks.donors import CIWD, TYPES
from flyby.hla import fetch_imgt_hla_fasta
data = Path("out/multimodal")
data.mkdir(exist_ok=True, parents=True)
for name, url in [("truth.tsv", TYPES), ("ciwd.csv", CIWD)]:
    if not (data / name).exists():
        datacache.fetch_file(url, destination=str(data / name))
if not (data / "hla_gen.fasta").exists():
    (data / "hla_gen.fasta").symlink_to(fetch_imgt_hla_fasta("3650", genomic=True).resolve())
PY
for group in new additional paired vienna long catalog; do
  python -m benchmarks.hla_multimodal prepare "$group" "$data" out/ranks --reference "$ref"
  python -m benchmarks.hla_multimodal call "$group" "$data" out/ranks
  python -m benchmarks.hla_multimodal score "$group" "$data" out/ranks
done
python -m benchmarks.hla_multimodal score paired "$data" out/ranks --include ont wes
python -m benchmarks.hla_multimodal score long "$data" out/ranks --include hifi wgs wes
```

The new group retained one donor per unused pedigree with a resolved
class I locus and an available high-coverage Illumina genome, ordered by
SHA-256 of `flyby30` plus donor ID. Exclude earlier benchmark families
and the catalog follow-up. The additional group pairs 106 earlier exomes
with new genomes. The paired and Vienna groups reuse previously studied
ONT libraries. The long group uses prior long-read donors with both
short-read assays, one per family. The catalog group targets non-common
CIWD names including donors with partial labels. Use the frozen manifest
for membership. Historical selection preceded the duplicate-label fix.

Score with known donor links and one assumed independent extraction per
assay. Use the same two or three inputs across comparisons. Unresolved
truth is excluded. A tied independent prediction fails exactness unless
a recheck explicitly resolves it. `joint_gains` and `joint_losses` are
paired changes relative to that row's method. CIWD counts measure
two-field names recovered at resolved loci. See [results and limits](../docs/multimodal-hla.md).

## Shared fragment scoring

Follow the setup in [matched genomic libraries](#matched-genomic-libraries)
through the reference and table downloads. Use IPD 3.65.0 for both panels.
The registered inputs combine [genomic libraries](hla_multimodal.tsv),
[12 earlier RNA donors](hla_assays.tsv) [17 additional families](hla_shared.tsv) and
[follow-up RNA libraries](hla_rna_followup.tsv) linked to the genomic families.
Use a fresh prediction directory. Calling checks the reference hashes,
sample counts and builds. Only scoring reads truth labels.

```sh
python - <<'PY'
from pathlib import Path
from flyby.hla import fetch_imgt_hla_fasta
path = Path("out/multimodal/hla_nuc.fasta")
if not path.exists():
    path.symlink_to(fetch_imgt_hla_fasta("3650", genomic=False).resolve())
PY
for group in development reserved catalog pilot rna followup; do
  dir="out/shared/$group"
  python -m benchmarks.hla_shared prepare "$group" "$data" "$dir" --reference "$ref"
  python -m benchmarks.hla_shared call "$group" "$data" "$dir" --cache out/shared/index
  python -m benchmarks.hla_shared score "$group" "$data" "$dir" > "$dir/summary.json"
done
```

Development includes the paired cohort and additional families whose
SHA-256 of `shared31` plus family ID starts with a byte below 128. Reserve
the other additional families and the new, Vienna and long groups. Keep
catalog separate. The new RNA manifest selects one eligible previously
unpaired Geuvadis donor per family in donor order, excluding families
already used for DNA testing. Call with known links at each library's
build. Do not use these slices as a patient identity panel.

The follow-up group reuses WES and WGS from the development and reserved
groups, with an additional Geuvadis library per donor. The group tests a
new library on existing DNA. Do not pool it with DNA as independent donors.
Use the archived sample links, the same indexed intervals and the mapped
counts in the manifest. One planned Geuvadis file (NA11918) failed index
verification and is excluded.

`shared_gains` and `shared_losses` compare exact sets on the same labels.
`without_*` omits an assay in three-library groups. `before_normal_guard`
retains the result before agreement safeguards. In `add_rna/wgs`, compare
independent WGS with the shared result after omitting WES. The `wes` arm
omits WGS and the `both` arm compares shared DNA with and without RNA.
Analogous arms cover ONT and HiFi. A gain corrects a failure and a loss
introduces one, including withheld calls. `added_assay_pp_95` gives paired
donor bootstrap intervals in percentage points for each arm. The
`high_weight_pairs` counts include reported pairs matching the model
leader with weight at least 0.95. This is an audit threshold only.
See [paired results](../docs/hla-reliability.md). With a local
`ciwd.csv`, report name recovery by CIWD category. The percentile interval
resamples donors with resolved labels 10,000 times with seed 31, keeping
each donor's paired calls and labels together. See
[shared scoring and limitations](../docs/shared-hla.md#evaluation).
