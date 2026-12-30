"""Two-stage tumor genome and immune-competence profiler."""

from __future__ import annotations

from .clonality import (
    ClonalityRow,
    build_clonality_rows,
    check_clonality_fit_health,
    fit_clonality,
    write_clonality_tsv,
)
from .cn import (
    canonical_chrom,
    infer_sex_karyotype,
    is_par_interval,
    load_depth_bins_json,
    lookup_segment,
    normal_cn_for_interval,
    profile_cn,
    write_cn_segments_tsv,
    write_purity_evidence_json,
)
from .hla import (
    build_discriminating_kmer_index,
    count_allele_reads_from_bam,
    count_allele_reads_from_sequences,
    curated_immune_escape_genes,
    fetch_imgt_hla_fasta,
    normalize_allele,
    profile_hla,
    write_mhc_allele_status_json,
)
from .models import (
    AnnotatedSv,
    ClonalityResult,
    ClonalityVariantFit,
    CopyNumberResult,
    CopyNumberSegment,
    DepthBin,
    HlaAlleleCall,
    HlaImmuneResult,
    ImmuneGeneDisruption,
    RnaContextResult,
    ScreenResult,
    SvEvent,
    TumorProfile,
)
from .pipeline import integrate, screen, screen_dna
from .rna import contextualize_rna, load_expression_tpm
from .sv import annotate_svs, extract_sv_breakpoints, parse_sv_vcf, write_sv_annotations_tsv
from .version import __version__

__all__ = [
    "AnnotatedSv",
    "ClonalityResult",
    "ClonalityRow",
    "ClonalityVariantFit",
    "CopyNumberResult",
    "CopyNumberSegment",
    "DepthBin",
    "HlaAlleleCall",
    "HlaImmuneResult",
    "ImmuneGeneDisruption",
    "RnaContextResult",
    "ScreenResult",
    "SvEvent",
    "TumorProfile",
    "__version__",
    "annotate_svs",
    "build_clonality_rows",
    "build_discriminating_kmer_index",
    "canonical_chrom",
    "check_clonality_fit_health",
    "contextualize_rna",
    "count_allele_reads_from_bam",
    "count_allele_reads_from_sequences",
    "curated_immune_escape_genes",
    "extract_sv_breakpoints",
    "fetch_imgt_hla_fasta",
    "fit_clonality",
    "infer_sex_karyotype",
    "integrate",
    "is_par_interval",
    "load_depth_bins_json",
    "load_expression_tpm",
    "lookup_segment",
    "normal_cn_for_interval",
    "normalize_allele",
    "parse_sv_vcf",
    "profile_cn",
    "profile_hla",
    "screen",
    "screen_dna",
    "write_clonality_tsv",
    "write_cn_segments_tsv",
    "write_mhc_allele_status_json",
    "write_purity_evidence_json",
    "write_sv_annotations_tsv",
]
