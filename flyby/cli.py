"""Thin command-line interface for ``flyby``."""

from __future__ import annotations

import argparse
import importlib
import json
import os
import sys
from collections.abc import Sequence
from dataclasses import fields
from pathlib import Path
from typing import TYPE_CHECKING, Any

from .settings import BUILDS, Settings
from .version import __version__

if TYPE_CHECKING:
    from .models import TumorProfile


def parse_alleles_arg(raw: str | None) -> list[str]:
    """Parse a comma-separated list of MHC alleles."""
    if not raw:
        return []
    return [tok.strip() for tok in raw.split(",") if tok.strip()]


COMMANDS = {
    "run": "Profile a specimen and write a results directory.",
    "screen": "Write reusable preliminary evidence as YAML.",
    "cn": "Estimate paired copy number or report relative depth.",
    "clone": "Fit mutation cell fractions and clusters.",
    "sv": "Reconcile structural variants with copy number.",
    "rna": "Summarize expression and RNA allele support.",
    "hla": "Export MHC and antigen-presentation status.",
    "cells": "Analyze cell counts and write per-cluster tables.",
    "qc": "Summarize read quality and sample evidence.",
}


_INPUT_HELP = {
    "tumor-bam": "Indexed tumor BAM or CRAM.",
    "normal-bam": "Indexed matched normal BAM or CRAM.",
    "germline-vcf": "Germline sites for allele balance and identity checks.",
    "targets": "BED intervals for targeted sequencing.",
    "somatic-vcf": "Somatic SNV and indel calls.",
    "coding-vcf": "Coding variants to merge with somatic calls.",
    "sv-vcf": "Structural variant calls.",
    "tumor-sample": "Tumor genotype column in DNA VCF files.",
    "normal-sample": "Matched normal genotype column in DNA VCF files.",
    "rna-bam": "Indexed RNA BAM or CRAM.",
    "rna-vcf": "RNA variant counts as VCF.",
    "rna-sample": "Sample column in RNA VCF.",
    "background-tpm": "Background gene TPM table.",
    "hla-fasta": "MHC reference FASTA.",
    "cells": "Cell count matrix as H5AD or TSV.",
    "cell-evidence": "Per-cell allele and mutation evidence TSV.",
    "cell-bam": "Indexed alignment with cell barcodes.",
    "cell-reference": "FASTA for single-cell variant discovery.",
    "cell-targets": "BED restricting single-cell variant discovery.",
    "tumor-cluster": "Reviewed tumor cluster label.",
    "reference-cluster": "Nonmalignant cluster used for comparison.",
    "cell-layer": "H5AD layer for counts (default X).",
    "cluster-col": "Cell metadata column for clusters.",
}


def _arguments(p: argparse.ArgumentParser, command: str) -> None:
    p.add_argument("--quiet", action="store_true", help="Suppress stdout.")
    aliases = {
        "run": "--output-dir",
        "cells": "--output-dir",
        "cn": "--output-tsv",
        "sv": "--output-tsv",
        "clone": "--output-tsv",
    }
    p.add_argument(
        "-o",
        "--output",
        aliases.get(command, "--output-json" if command != "screen" else "--output-yaml"),
        required=command == "run",
        help="Results directory." if command in ("run", "cells") else "Output file.",
    )
    p.add_argument("--patient-id", help="Patient identifier grouping specimens (default SAMPLE).")
    p.add_argument("--sample-id", help="Specimen identifier (default tumor or inherited from a screen).")
    p.add_argument(
        "--genome-build", choices=BUILDS, help="Build shared by all inputs (default GRCh38 or the screen build)."
    )
    p.add_argument(
        "--assay", choices=("wgs", "wes", "panel"), help="DNA assay for coverage and purity assumptions (default wgs)."
    )
    p.add_argument(
        "--preservation",
        choices=("unknown", "fresh", "frozen", "ffpe"),
        help="Sample preparation for QC and noise modeling (default unknown).",
    )
    p.add_argument("--backend", help="auto, numpy or parakeet:<target> (mps aliases metal)")
    p.add_argument("--reference-filename", "--reference", help="Indexed reference FASTA for CRAM and GC.")
    p.add_argument("--gene-bed", help="BED4 spans to add or override gene coordinates.")
    p.add_argument("--screen-yaml", help="Reuse evidence from a previous screen.")
    dna = p.add_argument_group("DNA and somatic variants")
    dna.add_argument("--scan-depth", action=argparse.BooleanOptionalAction, help="Compute coverage from alignments.")
    if command == "run":
        dna.add_argument("--fit-mutations", action=argparse.BooleanOptionalAction, help="Fit mutation clusters.")
    dna.add_argument("--depth-bins", "--cn-bins", help="Paired depth and BAF JSON.")
    for name in (
        "tumor-bam",
        "normal-bam",
        "germline-vcf",
        "targets",
        "somatic-vcf",
        "coding-vcf",
        "sv-vcf",
        "tumor-sample",
        "normal-sample",
    ):
        dna.add_argument("--" + name, help=_INPUT_HELP[name])
    rna = p.add_argument_group("RNA and MHC")
    rna.add_argument("--expression-tpm", "--expression-tsv", help="Gene-level TPM or Kallisto gene abundance table.")
    rna.add_argument(
        "--rna-mode",
        choices=("auto", "markers", "trufflepig"),
        help="Auto uses local RNA references. Markers skips decomposition. Trufflepig requests the external model.",
    )
    rna.add_argument("--cancer-type-hint", "--cancer-type", help="Known tumor type code for the background model.")
    rna.add_argument("--typed-alleles", "--alleles", type=parse_alleles_arg, help="Comma-separated typed alleles.")
    for name in ("rna-bam", "rna-vcf", "rna-sample", "background-tpm", "hla-fasta"):
        rna.add_argument("--" + name, help=_INPUT_HELP[name])
    for name in ("hla-dna-counts", "normal-hla-dna-counts", "hla-rna-counts"):
        help_text = "JSON file mapping typed alleles to counts."
        if name == "hla-rna-counts":
            help_text += " For multiple libraries, nest each mapping under its library name."
        rna.add_argument("--" + name, help=help_text)
    rna.add_argument("--include-class-ii", action="store_true", help="Include classical HLA-II in candidate searches.")
    rna.add_argument(
        "--infer-hla", action=argparse.BooleanOptionalAction, help="Search for provisional alleles if untyped."
    )
    if command in ("run", "cells", "qc"):
        cells = p.add_argument_group("Single-cell evidence")
        for name in (
            "cells",
            "cell-evidence",
            "cell-bam",
            "cell-reference",
            "cell-targets",
            "tumor-cluster",
            "reference-cluster",
            "cell-layer",
            "cluster-col",
        ):
            cells.add_argument("--" + name, help=_INPUT_HELP[name])
        cells.add_argument(
            "--deduplicate-umis",
            action=argparse.BooleanOptionalAction,
            help="Count one observation per cell, UMI and site.",
        )
        p.add_argument("--reads", help="FASTQ, FASTA or alignments for quality checks.")
        p.add_argument("--contaminant-fasta", help="FASTA sequences to screen for nonhuman markers.")
        p.add_argument(
            "--adapter-sequence",
            dest="adapter_sequences",
            action="append",
            help="Additional adapter to check, repeatable.",
        )
        p.add_argument(
            "--nonhuman-contig",
            dest="nonhuman_contigs",
            action="append",
            metavar="CONTIG=NAME",
            help="Label a nonhuman reference contig, repeatable.",
        )
    parameters = p.add_argument_group("Analysis settings")
    for field in fields(Settings):
        if field.name in {
            "include_class_ii",
            "rna_mode",
            "fit_mutations",
            "scan_depth",
            "assay",
            "preservation",
            "backend",
            "infer_hla",
            "deduplicate_umis",
        }:
            continue
        flags = ["--" + field.name.replace("_", "-")]
        if field.name == "max_clonality_variants":
            flags.append("--max-variants")
        kind = {"int": int, "float": float, "str": str}[str(field.type).split()[0]]
        parameters.add_argument(*flags, type=kind, help=f"Default {field.default}")


def build_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(prog="flyby", description="Explore tumor, RNA, immune and quality evidence.")
    parser.add_argument("--version", action="version", version=f"flyby {__version__}")
    sub = parser.add_subparsers(dest="command", required=True)
    for name, help_text in COMMANDS.items():
        p = sub.add_parser(
            name,
            aliases=["integrate"] if name == "run" else [],
            help=help_text,
            argument_default=argparse.SUPPRESS,
            description=help_text,
        )
        _arguments(p, name)
        if hasattr(p, "color"):
            setattr(p, "color", False)
    rank = sub.add_parser("rank-hla", help="Report provisional class I sets and alternative genotypes.")
    rank.add_argument("--bam", required=True, help="One indexed BAM or CRAM.")
    rank.add_argument("--assay", required=True, choices=("wes", "wgs", "rna"), help="Library assay.")
    rank.add_argument("--platform", required=True, choices=("short", "hifi", "ont", "other"), help="Read technology.")
    rank.add_argument("--genome-build", choices=BUILDS, default="GRCh38", help="Reference assembly.")
    rank.add_argument("--reference-filename", help="Reference FASTA for CRAM decoding.")
    rank.add_argument("--hla-fasta", help="Genomic HLA panel for DNA or coding panel for RNA.")
    rank.add_argument("--limit", type=int, default=5, help="Sets per list per gene (1 to 25).")
    rank.add_argument("--rescue", action="store_true", help="Test the experimental short-read WES HLA-B support rule.")
    rank.add_argument("--extend-ont", action="store_true", help="Test a screened second allele on ONT WGS.")
    rank.add_argument("--calibration", help="Matched short-read WES reliability table.")
    rank.add_argument("-o", "--output", help="Write ranking JSON here (default stdout).")
    patient = sub.add_parser("patient", help="Check genetic agreement across a patient manifest.")
    patient.add_argument(
        "--joint-hla",
        nargs="?",
        const="consensus",
        choices=("consensus", "shared"),
        default=False,
        help="Combine class I evidence after identity QC. Use shared for experimental fragment likelihoods.",
    )
    patient.add_argument(
        "--track-somatic", action="store_true", help="Recount tumor DNA SNVs across identity-verified runs."
    )
    patient.add_argument("--genomic-hla-fasta", help="Optional genomic HLA FASTA for patient DNA.")
    patient.add_argument("--coding-hla-fasta", help="Optional coding HLA FASTA for patient RNA.")
    for command in (rank, patient):
        command.add_argument(
            "--realign", action="store_true", help="Recheck selected short-read WES and WGS HLA-B pairs with edlib."
        )
        command.add_argument("--hla-cache", help="Directory for reusable class I reference indexes.")
    patient.add_argument("--manifest", required=True, help="Patient YAML with visits, specimens and runs.")
    patient.add_argument("--sites-vcf", required=True, help="Build-matched marker VCF with INFO/AF.")
    patient.add_argument("--max-sites", type=int, default=1000, help="Maximum number of markers (default 1000).")
    patient.add_argument("--as-of-day", type=int, help="Only include runs available through this day.")
    patient.add_argument("--reference-filename", help="Default reference FASTA for CRAM decoding.")
    patient.add_argument("-o", "--output", help="Write QC JSON here (default stdout).")
    if hasattr(parser, "color"):
        setattr(rank, "color", False)
        setattr(patient, "color", False)
        setattr(parser, "color", False)
    return parser


def _result(p: TumorProfile, cmd: str, out: str | None) -> dict[str, Any]:
    from .clonality import write_clonality_tsv
    from .cn import write_cn_segments_tsv
    from .pipeline import as_screen
    from .report import hla_expression
    from .sv import write_sv_annotations_tsv

    if cmd == "screen":
        return as_screen(p).to_dict()
    if cmd == "rna":
        rna = p.rna_context
        if not rna:
            raise ValueError("Provide gene TPM or RNA allele evidence")
        result = rna.to_dict()
        result["hla_expression"] = hla_expression(p)
        result["warnings"] = list(p.warnings)
        if stats := p.qc.get("read_qc", {}).get("rna"):
            result["read_qc"] = stats
        return result
    if cmd == "cn":
        if not p.cn:
            if not p.relative_depth:
                raise ValueError("Provide depth bins or tumor alignments")
            if out:
                from .report import write_table

                write_table(Path(out), p.relative_depth)
            return {"relative_depth": list(p.relative_depth), "purity": None}
        if out:
            write_cn_segments_tsv(p.cn, out)
        result = p.cn.to_dict()
        result["n_segments"] = len(result.pop("segments"))
        return result
    if cmd == "sv":
        if "sv_vcf" not in p.metadata["inputs"]:
            raise ValueError("Provide --sv-vcf")
        if out:
            write_sv_annotations_tsv(p.annotated_svs, out)
        return {"n_svs": len(p.annotated_svs), "immune_hits": sum(bool(a.immune_impact) for a in p.annotated_svs)}
    if cmd == "clone":
        if not p.clonality:
            raise ValueError("No fit. Check DNA purity and variant counts or use flyby run for the evidence table.")
        if out:
            write_clonality_tsv(p.clonality, out)
        return p.clonality.to_dict()
    if cmd == "hla":
        return p.hla_immune.to_vaxrank_mhc_allele_status()
    if cmd == "qc":
        return {**p.qc, "warnings": list(p.warnings)}
    if cmd == "cells":
        if not p.cells:
            raise ValueError("Provide --cells")
        return p.cells.summary()
    return {
        "patient_id": p.patient_id,
        "assessment": p.qc["sample_assessment"],
        "purity": p.purity.estimate,
        "rna_lineage": p.rna_context.lineage.get("leading_panel") if p.rna_context else None,
        "rna_background": p.rna_context.background_fractions if p.rna_context else {},
        "rna_residual": p.rna_context.residual_fraction if p.rna_context else None,
        "rna_content": p.rna_context.rna_purity_estimate if p.rna_context else None,
        "rna_content_range": p.rna_context.purity_range if p.rna_context else None,
        "rna_method": p.rna_context.source if p.rna_context else None,
        "rna_genes": len(p.rna_context.gene_tpm) if p.rna_context else 0,
        "rna_sites": len(p.rna_context.variant_counts) if p.rna_context else 0,
        "n_mutations": len(p.mutations),
        "n_segments": len(p.cn.segments) if p.cn else 0,
        "n_hla_alleles": len(p.hla_immune.alleles),
        "output_dir": out,
    }


def main(argv: Sequence[str] | None = None) -> int:
    """Handle input errors consistently across commands."""
    parser = build_parser()
    if "_ARGCOMPLETE" in os.environ:
        try:
            completion = importlib.import_module("argcomplete")
        except ImportError:
            return 0
        completion.autocomplete(parser, default_completer=completion.completers.SuppressCompleter())
        return 0
    args = sys.argv[1:] if argv is None else argv
    if not args:
        parser.print_help()
        return 0
    options = vars(parser.parse_args(args))
    import yaml

    from .common import dump_yaml, open_text, write_document
    from .pipeline import load_screen_yaml, run

    cmd = options.pop("command")
    out = options.pop("output", None)
    quiet = options.pop("quiet", False)
    try:
        if cmd in ("patient", "rank-hla"):
            from .hla_rank import rank_hla
            from .patient import profile_patient

            result = profile_patient(**options) if cmd == "patient" else rank_hla(**options)
            text = json.dumps(result, indent=2, allow_nan=False) + "\n"
            if out:
                Path(out).parent.mkdir(parents=True, exist_ok=True)
                write_document(out, text)
            else:
                sys.stdout.write(text)
            return 0
        if path := options.pop("screen_yaml", None):
            screen = load_screen_yaml(path)
            options["screen_result"] = screen
            options.setdefault("genome_build", screen.genome_build)
        if "nonhuman_contigs" in options:
            if any("=" not in v or not all(v.split("=", 1)) for v in options["nonhuman_contigs"]):
                raise ValueError("Expected --nonhuman-contig CONTIG=NAME")
            options["nonhuman_contigs"] = dict(v.split("=", 1) for v in options["nonhuman_contigs"])
        for key in ("hla_dna_counts", "normal_hla_dna_counts", "hla_rna_counts"):
            if key in options:
                with open_text(options[key]) as f:
                    counts = json.load(f)
                if not isinstance(counts, dict) or (
                    key != "hla_rna_counts" and any(type(v) is not int or v < 0 for v in counts.values())
                ):
                    raise ValueError("Expected nonnegative integer allele counts")
                options[key] = counts
        if cmd in {"run", "integrate", "cells"}:
            if cmd == "cells" and "cells" not in options:
                raise ValueError("Provide --cells")
            options["output_dir"] = out
        elif out:
            Path(out).parent.mkdir(parents=True, exist_ok=True)
        if cmd in {"cn", "clone", "sv", "qc"}:
            options.setdefault("infer_hla", False)
        if cmd in {"qc", "rna", "hla"}:
            options.setdefault("scan_depth", bool(options.get("targets") or options.get("germline_vcf")))
        if cmd not in {"run", "integrate", "clone"}:
            options["fit_mutations"] = False
        profile = run(**options)
        payload = _result(profile, cmd, out)
        text = dump_yaml(payload) if cmd == "screen" else json.dumps(payload, indent=2, allow_nan=False) + "\n"
        if out and cmd in {"rna", "screen", "hla", "qc"}:
            write_document(out, text)
        elif not quiet:
            sys.stdout.write(text)
    except (ValueError, TypeError, KeyError, IndexError, OSError, ImportError, RuntimeError, yaml.YAMLError) as exc:
        parser.error(str(exc))
    return 0
