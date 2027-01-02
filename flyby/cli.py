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

from .console import Progress, silent, summary
from .libraries import ASSAYS, assay_name, technology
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


class _RunHelp(argparse.RawDescriptionHelpFormatter):
    """Show common inputs on the first screen without changing accepted options."""

    visible = frozenset(
        {
            "help",
            "help_all",
            "output",
            "patient_id",
            "sample_id",
            "genome_build",
            "assay",
            "reference_filename",
            "screen_yaml",
            "tumor_bam",
            "normal_bam",
            "somatic_vcf",
            "germline_vcf",
            "purity",
            "targets",
            "depth_bins",
            "sv_vcf",
            "rna_bam",
            "rna_vcf",
            "expression_tpm",
            "typed_alleles",
            "infer_hla",
            "hla_fasta",
            "cells",
            "reads",
            "progress",
            "quiet",
            "summary",
        }
    )

    def add_argument(self, action):
        if action.dest in self.visible:
            super().add_argument(action)


def _display(p, *, concise=False):
    group = p.add_argument_group("Terminal output")
    messages = group.add_mutually_exclusive_group()
    messages.add_argument(
        "--progress",
        action=argparse.BooleanOptionalAction,
        default=None,
        help="Show elapsed stages on stderr (default when stderr is a terminal).",
    )
    messages.add_argument("--quiet", action="store_true", help="Suppress progress and stdout.")
    if concise:
        group.add_argument(
            "--summary", action="store_true", help="Print a short report on stdout. Use -o to keep the full results."
        )


def _arguments(p: argparse.ArgumentParser, command: str, advanced: bool) -> None:
    p.add_argument("--help-all", action="help", help="Show all inputs, analysis settings and defaults.")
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
        metavar="DIR" if command in ("run", "cells") else "FILE",
        help="Results directory." if command in ("run", "cells") else "Output file.",
    )
    p.add_argument("--patient-id", metavar="ID", help="Patient identifier grouping specimens (default SAMPLE).")
    p.add_argument("--sample-id", metavar="ID", help="Specimen identifier (default tumor or inherited from a screen).")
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
    p.add_argument(
        "--reference-filename", "--reference", metavar="FASTA", help="Indexed reference FASTA for CRAM and GC."
    )
    p.add_argument("--gene-bed", metavar="BED", help="BED4 spans to add or override gene coordinates.")
    p.add_argument("--screen-yaml", metavar="FILE", help="Reuse evidence from a previous screen.")
    dna = p.add_argument_group("DNA and somatic variants")
    dna.add_argument("--scan-depth", action=argparse.BooleanOptionalAction, help="Compute coverage from alignments.")
    if command == "run":
        dna.add_argument("--fit-mutations", action=argparse.BooleanOptionalAction, help="Fit mutation clusters.")
    dna.add_argument("--depth-bins", "--cn-bins", metavar="JSON", help="Paired depth and BAF JSON.")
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
        dna.add_argument("--" + name, metavar="NAME" if name.endswith("-sample") else "FILE", help=_INPUT_HELP[name])
    rna = p.add_argument_group("RNA")
    rna.add_argument(
        "--expression-tpm", "--expression-tsv", metavar="TSV", help="Gene-level TPM or Kallisto gene abundance table."
    )
    rna.add_argument(
        "--rna-mode",
        choices=("auto", "markers", "trufflepig"),
        help="Auto uses local RNA references. Markers skips decomposition. Trufflepig requests the external model.",
    )
    rna.add_argument("--cancer-type-hint", "--cancer-type", help="Known tumor type code for the background model.")
    for name in ("rna-bam", "rna-vcf", "rna-sample", "background-tpm"):
        rna.add_argument("--" + name, metavar="NAME" if name.endswith("-sample") else "FILE", help=_INPUT_HELP[name])
    hla = p.add_argument_group("HLA and antigen presentation")
    hla.add_argument(
        "--typed-alleles", "--alleles", type=parse_alleles_arg, metavar="LIST", help="Comma-separated typed alleles."
    )
    hla.add_argument("--hla-fasta", metavar="FASTA", help=_INPUT_HELP["hla-fasta"])
    for name in ("hla-dna-counts", "normal-hla-dna-counts", "hla-rna-counts"):
        help_text = "JSON file mapping typed alleles to counts."
        if name == "hla-rna-counts":
            help_text += " For multiple libraries, nest each mapping under its library name."
        hla.add_argument("--" + name, help=help_text)
    hla.add_argument("--include-class-ii", action="store_true", help="Include classical HLA-II in candidate searches.")
    hla.add_argument(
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
        qc = p.add_argument_group("Read quality and contamination")
        qc.add_argument("--reads", metavar="FILE", help="FASTQ, FASTA or alignments for quality checks.")
        qc.add_argument("--contaminant-fasta", help="FASTA sequences to screen for nonhuman markers.")
        qc.add_argument(
            "--adapter-sequence",
            dest="adapter_sequences",
            action="append",
            help="Additional adapter to check, repeatable.",
        )
        qc.add_argument(
            "--nonhuman-contig",
            dest="nonhuman_contigs",
            action="append",
            metavar="CONTIG=NAME",
            help="Label a nonhuman reference contig, repeatable.",
        )
    _display(p, concise=command == "run")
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
        help_text = f"Default {field.default}" if advanced else argparse.SUPPRESS
        if field.name == "purity":
            help_text = "Condition on an independent tumor DNA fraction, e.g. 0.25."
        parameters.add_argument(*flags, type=kind, help=help_text)


def _hla_commands(sub):
    patient = sub.add_parser(
        "patient",
        help="Check identity, compare libraries and infer shared HLA.",
        usage="%(prog)s --manifest FILE --sites-vcf VCF [options]",
        description="Check every library pair before combining evidence across visits.",
        formatter_class=argparse.RawDescriptionHelpFormatter,
        epilog="Example\n  flyby patient --manifest case.yaml --sites-vcf snps.vcf.gz --summary",
    )
    inputs = patient.add_argument_group("Required inputs")
    inputs.add_argument(
        "--manifest", required=True, metavar="FILE", help="Patient YAML with visits, specimens and runs."
    )
    inputs.add_argument("--sites-vcf", required=True, metavar="VCF", help="Build-matched SNP panel with INFO/AF.")
    scope = patient.add_argument_group("Identity and visits")
    scope.add_argument(
        "--max-sites", type=int, default=1000, metavar="N", help="Fingerprint marker limit (default 1000)."
    )
    scope.add_argument(
        "--workers",
        type=int,
        default=min(8, os.cpu_count() or 1),
        metavar="N",
        help="Parallel fingerprint readers (default up to 8). Use 1 for serial scans.",
    )
    scope.add_argument(
        "--verified-subset",
        action="store_true",
        help="Skip isolated low-coverage runs only if all remaining pairs match.",
    )
    scope.add_argument(
        "--evidence-cache", metavar="DIR", help="Reuse sensitive per-library evidence in a private directory."
    )
    scope.add_argument("--as-of-day", type=int, metavar="DAY", help="Include only runs available by this day.")
    scope.add_argument("--track-somatic", action="store_true", help="Recount tumor SNVs after identity checks.")
    hla = patient.add_argument_group("Joint HLA")
    hla.add_argument(
        "--joint-hla",
        nargs="?",
        const="consensus",
        choices=("consensus", "shared"),
        default=False,
        help="Use consensus by default when requested. Choose shared to rescore fragments (experimental).",
    )
    hla.add_argument("--joint-calibration", metavar="FILE", help="Matched shared HLA calibration counts.")
    hla.add_argument("--genomic-hla-fasta", metavar="FASTA", help="Genomic HLA reference for DNA.")
    hla.add_argument("--coding-hla-fasta", metavar="FASTA", help="Coding HLA reference for RNA.")

    rank = sub.add_parser(
        "rank-hla",
        help="Rank HLA class I candidates in one library.",
        usage="%(prog)s --bam FILE --assay TYPE --platform TECH [options]",
        description="Inspect provisional HLA-A, HLA-B and HLA-C calls and alternative sets.",
        formatter_class=argparse.RawDescriptionHelpFormatter,
        epilog="Example\n  flyby rank-hla --bam normal.bam --assay wes --platform short --summary",
    )
    reads = rank.add_argument_group("Required inputs")
    reads.add_argument("--bam", required=True, metavar="FILE", help="One indexed BAM or CRAM.")
    reads.add_argument(
        "--assay",
        required=True,
        type=lambda s: assay_name(s).lower(),
        choices=ASSAYS,
        help="scRNA requires corrected CB and UB tags.",
    )
    reads.add_argument(
        "--platform",
        required=True,
        type=lambda s: technology(s, strict=True),
        choices=("short", "hifi", "ont", "other"),
        help="Accepts ILMN, Illumina, ONT and PacBio labels. Specify HiFi for consensus reads.",
    )
    ranking = rank.add_argument_group("Ranking")
    ranking.add_argument(
        "--genome-build", choices=BUILDS, default="GRCh38", help="Reference assembly (default GRCh38)."
    )
    ranking.add_argument("--hla-fasta", metavar="FASTA", help="Genomic panel for DNA or coding panel for RNA.")
    ranking.add_argument(
        "--limit", type=int, default=5, metavar="N", help="Sets per list per gene (1 to 25, default 5)."
    )
    ranking.add_argument("--rescue", action="store_true", help="Experimental WES HLA-B support rule.")
    ranking.add_argument("--extend-ont", action="store_true", help="Test a screened second allele on ONT WGS.")
    ranking.add_argument("--calibration", metavar="FILE", help="Matched short-read WES reliability table.")
    for command, section in [(rank, ranking), (patient, hla)]:
        section.add_argument("--realign", action="store_true", help="Recheck short-read DNA HLA-B pairs with edlib.")
        section.add_argument("--hla-cache", metavar="DIR", help="Reuse reference indexes across runs.")
        command.add_argument(
            "--reference-filename", "--reference", metavar="FASTA", help="Reference for CRAM decoding."
        )
        command.add_argument("-o", "--output", metavar="FILE", help="Write full JSON to a file (default stdout).")
        _display(command, concise=True)


def build_parser(*, advanced: bool = True) -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(
        prog="flyby",
        usage="%(prog)s COMMAND [options]",
        formatter_class=argparse.RawDescriptionHelpFormatter,
        description="Integrate tumor, normal and RNA evidence.\n\n"
        "Workflows\n"
        "  run          Profile one specimen and write a results directory.\n"
        "  patient      Check identity, compare libraries and infer shared HLA.\n"
        "  rank-hla     Rank HLA class I candidates in one library.\n"
        "  screen       Save preliminary evidence for reuse.\n\n"
        "Focused analyses\n" + "\n".join(f"  {k:<12} {v}" for k, v in COMMANDS.items() if k not in ("run", "screen")),
        epilog="Start here\n"
        "  flyby run --somatic-vcf calls.vcf -o results\n"
        "  flyby patient --manifest patient.yaml --sites-vcf panel.vcf.gz\n"
        "  flyby rank-hla --bam normal.bam --assay wes --platform short\n\n"
        "Use flyby COMMAND --help for inputs. The integrate alias runs flyby run.",
    )
    parser.add_argument("--version", action="version", version=f"flyby {__version__}")
    sub = parser.add_subparsers(prog="flyby", dest="command", help=argparse.SUPPRESS, metavar="COMMAND", required=True)
    for name, help_text in COMMANDS.items():
        usage = "%(prog)s [inputs] -o DIR [options]" if name == "run" else "%(prog)s [inputs] [options]"
        p = sub.add_parser(
            name,
            aliases=["integrate"] if name == "run" else [],
            help=help_text,
            usage=usage,
            argument_default=argparse.SUPPRESS,
            description=help_text
            + (
                "\n\nExample\n  flyby run --somatic-vcf calls.vcf --expression-tpm genes.tsv -o results"
                if name == "run"
                else ""
            ),
            formatter_class=_RunHelp if name == "run" and not advanced else argparse.RawDescriptionHelpFormatter,
        )
        _arguments(p, name, advanced)
    _hla_commands(sub)
    if hasattr(parser, "color"):
        for child in (parser, *sub.choices.values()):
            setattr(child, "color", False)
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
    args = sys.argv[1:] if argv is None else argv
    parser = build_parser(advanced="--help-all" in args or "_ARGCOMPLETE" in os.environ)
    if "_ARGCOMPLETE" in os.environ:
        try:
            completion = importlib.import_module("argcomplete")
        except ImportError:
            return 0
        completion.autocomplete(parser, default_completer=completion.completers.SuppressCompleter())
        return 0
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
    concise = options.pop("summary", False)
    show_progress = options.pop("progress", None)
    terminal = Progress(False if quiet else show_progress)
    progress = terminal if terminal.enabled else silent
    if quiet and concise:
        parser.error("Choose either --summary or --quiet")
    if cmd in ("patient", "rank-hla") and quiet and not out:
        parser.error("Use -o FILE with --quiet to save the report")
    try:
        if cmd in ("patient", "rank-hla"):
            from .hla_rank import rank_hla
            from .patient import profile_patient

            result = (
                profile_patient(**options, progress=progress)
                if cmd == "patient"
                else rank_hla(**options, progress=progress)
            )
            if out or not concise:
                text = json.dumps(result, indent=2, allow_nan=False) + "\n"
            if out:
                Path(out).parent.mkdir(parents=True, exist_ok=True)
                write_document(out, text)
            if concise:
                sys.stdout.write(summary(cmd, result))
            elif not out:
                sys.stdout.write(text)
            progress("Done. Full report saved." if out else "Done.")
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
        profile = run(**options, progress=progress)
        payload = _result(profile, cmd, out)
        text = dump_yaml(payload) if cmd == "screen" else json.dumps(payload, indent=2, allow_nan=False) + "\n"
        if out and cmd in {"rna", "screen", "hla", "qc"}:
            write_document(out, text)
        elif not quiet:
            sys.stdout.write(summary(cmd, payload) if concise else text)
        progress("Done. Results saved." if out else "Done.")
    except (ValueError, TypeError, KeyError, IndexError, OSError, ImportError, RuntimeError, yaml.YAMLError) as exc:
        parser.error(str(exc))
    return 0
