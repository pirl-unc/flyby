# ponder

Two-stage tumor genome and immune-competence profiler for Python 3.11+ (zero R, Java, or Perl):

1. **Step 1 — Early parallel screening (`ponder screen`)** *(zero somatic VCF required)*:
   - **DNA preview:** normal sex karyotype (`XY`/`XX`), multi-resolution read-depth + germline het-SNP BAF copy number & LOH (`PAR1`/`PAR2` diploid scaling and non-PAR male `chrX`/`chrY` BAF-free segmentation), preliminary purity/ploidy/WGD, and allele-specific HLA DNA 21-mer read counts.
   - **RNA context (`ponder rna`, runnable in parallel):** lightweight RNA deconvolution (delegating to `pirlygenes` / `trufflepig` when installed for lineage, RNA purity prior, and TME/APM activity without plotting/UI overhead), paired DNA/RNA donor concordance, and allele-specific HLA RNA 21-mer counts.
2. **Step 2 — Comprehensive somatic integration (`ponder integrate`)** *(once somatic SNVs/indels + SVs arrive)*:
   - **Joint CN / LOH / purity / ploidy (`ponder cn`):** combines WGS depth + phased germline het BAF + somatic SNV VAF peaks + RNA purity prior + SV breakpoint hints (`cn_segments.tsv`).
   - **WGS CN ↔ SV reconciliation (`ponder sv`):** computes left/right breakpoint `ΔCN`, Junction Copy Number (`JCN`), SV CCF, unmated breakend arm-CN interpretation, complex-event clustering, and focal immune/driver SV disruption.
   - **Parakeet CAVI clonality (`ponder clone`):** forces 100% of coding somatic variants (SNVs + indels) plus strided genome-wide somatic SNVs onto a `[0.01, 1.00]` CCF grid conditioned on joint CN and purity (`clonality.tsv`).
   - **Integrated HLA-LOH & immune competence (`ponder hla`):** synthesizes joint purity, `chr6p` allele-specific CN, Parakeet-accelerated 21-mer DNA/RNA HLA allele counts (`IPD-IMGT/HLA` via `datacache`, species-agnostic parsing via `mhcgnomes`), somatic HLA/APM SNVs/indels, and HLA/immune-locus SVs (using curated gene sets from `pirlygenes`) into Vaxrank-native `mhc_allele_status.json` and `tumor_state.yaml`.

## Quick Start

```python
import ponder

# Step 1: fast early pass (DNA and/or RNA, no somatic VCF needed)
dna_screen = ponder.screen_dna(depth_bins, typed_alleles=["HLA-A*01:01", "HLA-B*08:01", "HLA-B*40:02"])
rna_ctx = ponder.contextualize_rna(expression_tpm)

# Step 2: full integration once somatic SNVs/indels + SVs are ready
profile = ponder.integrate(
    depth_bins=depth_bins,
    somatic_vcf="somatic.vcf.gz",
    coding_vcf="coding.vcf.gz",
    sv_vcf="sv.vcf.gz",
    typed_alleles=["HLA-A*01:01", "HLA-B*08:01", "HLA-B*40:02"],
    rna_context=rna_ctx,
    output_dir="out/ponder",
)
```

```sh
ponder screen --cn-bins cn_bins.json --alleles HLA-A*01:01,HLA-B*08:01 -o out/screen.yaml
ponder integrate --cn-bins cn_bins.json --somatic-vcf somatic.vcf.gz --coding-vcf coding.vcf.gz --sv-vcf sv.vcf.gz --alleles HLA-A*01:01,HLA-B*08:01 -o out/
```
