"""Exploratory tumor genome and immune-competence profiler."""

from importlib import import_module
from typing import Any

from .version import __version__

# Keep version, help and completion independent of the scientific stack.
_EXPORTS = {
    "AnnotatedSv": "models",
    "CellData": "singlecell",
    "CellProfile": "singlecell",
    "ClonalityResult": "models",
    "ClonalityRow": "models",
    "ClonalityVariantFit": "models",
    "CopyNumberResult": "models",
    "CopyNumberSegment": "models",
    "DepthBin": "models",
    "HlaAlleleCall": "models",
    "HlaImmuneResult": "models",
    "ImmuneGeneDisruption": "models",
    "Inputs": "pipeline",
    "Purity": "models",
    "RnaContextResult": "models",
    "ScreenResult": "models",
    "Settings": "settings",
    "SvEvent": "models",
    "TumorProfile": "models",
    "Variant": "variants",
    "annotate_svs": "sv",
    "build_clonality_rows": "clonality",
    "build_discriminating_kmer_index": "hla",
    "canonical_chrom": "cn",
    "check_clonality_fit_health": "clonality",
    "contextualize_rna": "rna",
    "count_allele_reads_from_bam": "hla",
    "count_allele_reads_from_sequences": "hla",
    "curated_immune_escape_genes": "hla",
    "depth_from_bams": "reads",
    "estimate_lineage": "rna",
    "estimate_purity": "evidence",
    "expression_sensitivity": "rna",
    "extract_sv_breakpoints": "sv",
    "fetch_imgt_hla_fasta": "hla",
    "fit_clonality": "clonality",
    "hla_expression": "report",
    "infer_hla_candidates": "hla_typing",
    "infer_sex_karyotype": "cn",
    "integrate": "pipeline",
    "is_par_interval": "cn",
    "load_cells": "singlecell",
    "load_depth_bins_json": "cn",
    "load_expression_tpm": "rna",
    "load_hla_panel": "hla_typing",
    "load_screen_yaml": "pipeline",
    "lookup_segment": "cn",
    "mutation_batches": "evidence",
    "mutation_table": "evidence",
    "normal_cn_for_interval": "cn",
    "normalize_allele": "hla",
    "parse_sv_vcf": "sv",
    "pileup_counts": "reads",
    "profile_cells": "singlecell",
    "profile_cn": "cn",
    "fit_joint_calibration": "reliability",
    "profile_patient": "patient",
    "profile_hla": "hla",
    "purity_evidence": "report",
    "rank_hla": "hla_rank",
    "read_qc": "reads",
    "read_variants": "variants",
    "run": "pipeline",
    "screen": "pipeline",
    "screen_dna": "pipeline",
    "summary_markdown": "report",
    "write_clonality_tsv": "clonality",
    "write_cn_segments_tsv": "cn",
    "write_mhc_allele_status_json": "hla",
    "write_profile": "report",
    "write_sv_annotations_tsv": "sv",
}


def __getattr__(name: str) -> Any:
    if name not in _EXPORTS:
        raise AttributeError(f"module {__name__!r} has no attribute {name!r}")
    value = getattr(import_module(f".{_EXPORTS[name]}", __name__), name)
    globals()[name] = value
    return value


def __dir__() -> list[str]:
    return sorted(set(globals()) | _EXPORTS.keys())


# Older direct imports remain available. Star imports expose the main workflow.
__all__ = [
    "CellData",
    "DepthBin",
    "Inputs",
    "Purity",
    "Settings",
    "SvEvent",
    "TumorProfile",
    "Variant",
    "__version__",
    "annotate_svs",
    "contextualize_rna",
    "estimate_lineage",
    "fit_clonality",
    "fit_joint_calibration",
    "hla_expression",
    "load_screen_yaml",
    "profile_cells",
    "profile_cn",
    "profile_hla",
    "profile_patient",
    "rank_hla",
    "read_qc",
    "read_variants",
    "run",
    "screen",
    "write_profile",
]
