"""Thin command-line interface for ``ponder``."""

from __future__ import annotations

import argparse
import json
import sys
from collections.abc import Sequence
from pathlib import Path

import yaml

from .clonality import build_clonality_rows, fit_clonality
from .cn import load_depth_bins_json, load_somatic_snv_vafs, profile_cn
from .hla import profile_hla
from .pipeline import integrate, screen
from .rna import contextualize_rna
from .sv import annotate_svs, parse_sv_vcf
from .version import __version__


def parse_alleles_arg(raw: str | None) -> list[str]:
    """Parse a comma-separated list of MHC alleles."""
    if not raw:
        return []
    return [tok.strip() for tok in raw.split(",") if tok.strip()]


def build_parser() -> argparse.ArgumentParser:
    """Construct the ``ponder`` CLI argument parser."""
    parser = argparse.ArgumentParser(
        prog="ponder",
        description="Two-stage tumor genome and immune-competence profiler (CN/LOH, SV-CN, clonality, HLA/APM).",
    )
    parser.add_argument("--version", action="version", version=f"ponder {__version__}")
    sub = parser.add_subparsers(dest="command", required=True)

    # Step 1: screen
    p_screen = sub.add_parser("screen", help="Step 1 fast screening over DNA bins and/or RNA TPM (no somatic VCF).")
    p_screen.add_argument("--patient-id", default="SAMPLE", help="Patient or sample identifier.")
    p_screen.add_argument("--cn-bins", help="Path to JSON depth/BAF bins file.")
    p_screen.add_argument("--expression-tsv", help="Path to gene-level RNA expression TSV/CSV.")
    p_screen.add_argument("--genome-build", default="GRCh38", help="Reference genome build (GRCh38 or GRCh37).")
    p_screen.add_argument("--backend", default="auto", help="Compute backend (auto, numpy, parakeet:<target>).")
    p_screen.add_argument("-o", "--output", help="Output YAML path for Step 1 screen summary.")

    # Step 1B: rna
    p_rna = sub.add_parser("rna", help="Lightweight RNA deconvolution, purity prior, and TME/APM scoring.")
    p_rna.add_argument("--expression-tsv", required=True, help="Path to gene-level RNA expression TSV/CSV.")
    p_rna.add_argument("--cancer-type", help="Optional TCGA cancer type hint (e.g., SKCM, LUAD).")
    p_rna.add_argument("-o", "--output", help="Output JSON path for RNA context summary.")

    # Step 2 modular: cn
    p_cn = sub.add_parser("cn", help="Infer allele-specific copy number, purity, ploidy, WGD, and sex karyotype.")
    p_cn.add_argument("--cn-bins", required=True, help="Path to JSON depth/BAF bins file.")
    p_cn.add_argument("--somatic-vcf", help="Optional somatic SNV VCF to anchor purity/ploidy.")
    p_cn.add_argument("--rna-purity-prior", type=float, help="Optional RNA purity estimate in (0, 1].")
    p_cn.add_argument("--genome-build", default="GRCh38", help="Reference genome build (GRCh38 or GRCh37).")
    p_cn.add_argument("--backend", default="auto", help="Compute backend (auto, numpy, parakeet:<target>).")
    p_cn.add_argument("-o", "--output-tsv", help="Output path for 1-based inclusive cn_segments.tsv.")

    # Step 2 modular: sv
    p_sv = sub.add_parser("sv", help="Reconcile somatic SVs against broad WGS copy-number segments.")
    p_sv.add_argument("--cn-bins", required=True, help="Path to JSON depth/BAF bins file.")
    p_sv.add_argument("--sv-vcf", required=True, help="Path to somatic SV VCF (Severus, Manta, Delly, etc.).")
    p_sv.add_argument("--genome-build", default="GRCh38", help="Reference genome build (GRCh38 or GRCh37).")
    p_sv.add_argument("-o", "--output-tsv", help="Output path for sv_annotations.tsv.")

    # Step 2 modular: clone
    p_clone = sub.add_parser("clone", help="Run coding-priority Parakeet CAVI clonal deconvolution.")
    p_clone.add_argument("--cn-bins", required=True, help="Path to JSON depth/BAF bins file.")
    p_clone.add_argument("--somatic-vcf", required=True, help="Path to genome-wide somatic VCF.")
    p_clone.add_argument("--coding-vcf", help="Optional coding somatic VCF (all coding variants prioritized).")
    p_clone.add_argument("--sample-id", default="tumor", help="Sample name written to clonality.tsv.")
    p_clone.add_argument("--max-variants", type=int, default=2500, help="Maximum total variants in clonality fit.")
    p_clone.add_argument("--genome-build", default="GRCh38", help="Reference genome build (GRCh38 or GRCh37).")
    p_clone.add_argument("--backend", default="auto", help="Compute backend (auto, numpy, parakeet:<target>).")
    p_clone.add_argument("-o", "--output-tsv", help="Output path for Vaxrank-compatible clonality.tsv.")

    # Step 2 modular: hla
    p_hla = sub.add_parser("hla", help="Assess allele-specific HLA status and immune-escape gene disruptions.")
    p_hla.add_argument(
        "--alleles", required=True, help="Comma-separated typed MHC alleles (e.g., HLA-A*01:01,HLA-B*08:01)."
    )
    p_hla.add_argument("--cn-bins", help="Optional JSON depth/BAF bins file for chr6p/immune-locus CN.")
    p_hla.add_argument("--somatic-vcf", help="Optional somatic VCF for HLA/APM coding mutations.")
    p_hla.add_argument("--genome-build", default="GRCh38", help="Reference genome build (GRCh38 or GRCh37).")
    p_hla.add_argument("-o", "--output-json", help="Output path for Vaxrank mhc_allele_status.json.")

    # Step 2 full: integrate
    p_int = sub.add_parser(
        "integrate", help="Step 2 comprehensive integration of CN, SVs, clonality, RNA, and HLA/APM."
    )
    p_int.add_argument("--patient-id", default="SAMPLE", help="Patient identifier.")
    p_int.add_argument("--sample-id", default="tumor", help="Tumor sample identifier.")
    p_int.add_argument("--cn-bins", required=True, help="Path to JSON depth/BAF bins file.")
    p_int.add_argument("--somatic-vcf", help="Path to genome-wide somatic SNV/indel VCF.")
    p_int.add_argument("--coding-vcf", help="Optional coding somatic VCF (all coding variants included in clonality).")
    p_int.add_argument("--sv-vcf", help="Optional somatic SV VCF.")
    p_int.add_argument("--expression-tsv", help="Optional gene-level RNA expression TSV/CSV.")
    p_int.add_argument("--alleles", help="Comma-separated typed MHC alleles.")
    p_int.add_argument("--genome-build", default="GRCh38", help="Reference genome build (GRCh38 or GRCh37).")
    p_int.add_argument("--max-variants", type=int, default=2500, help="Maximum total variants in clonality fit.")
    p_int.add_argument("--backend", default="auto", help="Compute backend (auto, numpy, parakeet:<target>).")
    p_int.add_argument("-o", "--output-dir", required=True, help="Output directory for Vaxrank-ready artifacts.")

    return parser


def main(argv: Sequence[str] | None = None) -> int:
    """Entry point for the ``ponder`` CLI."""
    parser = build_parser()
    args = parser.parse_args(argv)

    if args.command == "screen":
        res = screen(
            patient_id=args.patient_id,
            depth_bins=args.cn_bins,
            expression_tpm=args.expression_tsv,
            genome_build=args.genome_build,
            backend=args.backend,
            output_yaml=args.output,
        )
        if not args.output:
            sys.stdout.write(yaml.safe_dump(res.to_dict(), sort_keys=False))
        return 0

    if args.command == "rna":
        rna_res = contextualize_rna(args.expression_tsv, cancer_type_hint=args.cancer_type)
        text = json.dumps(rna_res.to_dict(), indent=2) + "\n"
        if args.output:
            out = Path(args.output)
            out.parent.mkdir(parents=True, exist_ok=True)
            out.write_text(text, encoding="utf-8")
        else:
            sys.stdout.write(text)
        return 0

    if args.command == "cn":
        bins = load_depth_bins_json(args.cn_bins)
        vafs = load_somatic_snv_vafs(args.somatic_vcf) if args.somatic_vcf else None
        cn_res = profile_cn(
            bins,
            genome_build=args.genome_build,
            somatic_vafs=vafs,
            rna_purity_prior=args.rna_purity_prior,
            backend=args.backend,
            output_tsv=args.output_tsv,
        )
        sys.stdout.write(
            json.dumps(
                {
                    "purity": cn_res.purity,
                    "ploidy": cn_res.ploidy,
                    "wgd": cn_res.wgd,
                    "inferred_sex": cn_res.inferred_sex,
                    "n_segments": len(cn_res.segments),
                    "backend_used": cn_res.backend_used,
                },
                indent=2,
            )
            + "\n"
        )
        return 0

    if args.command == "sv":
        bins = load_depth_bins_json(args.cn_bins)
        cn_res = profile_cn(bins, genome_build=args.genome_build)
        events = parse_sv_vcf(args.sv_vcf)
        annotated = annotate_svs(events, cn_res, genome_build=args.genome_build, output_tsv=args.output_tsv)
        sys.stdout.write(
            json.dumps({"n_svs": len(annotated), "immune_hits": sum(1 for a in annotated if a.immune_impact)}, indent=2)
            + "\n"
        )
        return 0

    if args.command == "clone":
        bins = load_depth_bins_json(args.cn_bins)
        cn_res = profile_cn(bins, genome_build=args.genome_build, backend=args.backend)
        rows, _, coding_tot = build_clonality_rows(
            args.somatic_vcf,
            cn_res,
            sample_id=args.sample_id,
            coding_vcf=args.coding_vcf,
            max_variants=args.max_variants,
            genome_build=args.genome_build,
        )
        fit = fit_clonality(
            rows,
            backend=args.backend,
            coding_variants_total=coding_tot,
            output_tsv=args.output_tsv,
        )
        sys.stdout.write(json.dumps(fit.to_dict(), indent=2) + "\n")
        return 0

    if args.command == "hla":
        cn_res = (
            profile_cn(load_depth_bins_json(args.cn_bins), genome_build=args.genome_build) if args.cn_bins else None
        )
        hla_res = profile_hla(
            parse_alleles_arg(args.alleles),
            cn_result=cn_res,
            somatic_vcf=args.somatic_vcf,
            genome_build=args.genome_build,
            output_json=args.output_json,
        )
        if not args.output_json:
            sys.stdout.write(json.dumps(hla_res.to_vaxrank_mhc_allele_status(), indent=2) + "\n")
        return 0

    if args.command == "integrate":
        profile = integrate(
            depth_bins=args.cn_bins,
            patient_id=args.patient_id,
            sample_id=args.sample_id,
            genome_build=args.genome_build,
            somatic_vcf=args.somatic_vcf,
            coding_vcf=args.coding_vcf,
            sv_vcf=args.sv_vcf,
            expression_tpm=args.expression_tsv,
            typed_alleles=parse_alleles_arg(args.alleles),
            max_clonality_variants=args.max_variants,
            backend=args.backend,
            output_dir=args.output_dir,
        )
        sys.stdout.write(
            json.dumps(
                {
                    "patient_id": profile.patient_id,
                    "purity": profile.cn.purity,
                    "ploidy": profile.cn.ploidy,
                    "wgd": profile.cn.wgd,
                    "inferred_sex": profile.cn.inferred_sex,
                    "n_segments": len(profile.cn.segments),
                    "n_svs": len(profile.annotated_svs),
                    "n_hla_alleles": len(profile.hla_immune.alleles),
                    "output_dir": str(args.output_dir),
                },
                indent=2,
            )
            + "\n"
        )
        return 0

    return 2
