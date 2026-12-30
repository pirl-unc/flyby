"""Exploratory tumor genome and immune-competence profiler."""

from __future__ import annotations

from .clonality import (
    build_clonality_rows as build_clonality_rows,
)
from .clonality import (
    check_clonality_fit_health as check_clonality_fit_health,
)
from .clonality import (
    fit_clonality,
)
from .clonality import (
    write_clonality_tsv as write_clonality_tsv,
)
from .cn import (
    canonical_chrom as canonical_chrom,
)
from .cn import (
    infer_sex_karyotype as infer_sex_karyotype,
)
from .cn import (
    is_par_interval as is_par_interval,
)
from .cn import (
    load_depth_bins_json as load_depth_bins_json,
)
from .cn import (
    lookup_segment as lookup_segment,
)
from .cn import (
    normal_cn_for_interval as normal_cn_for_interval,
)
from .cn import (
    profile_cn,
)
from .cn import (
    write_cn_segments_tsv as write_cn_segments_tsv,
)
from .evidence import estimate_purity as estimate_purity
from .evidence import mutation_table as mutation_table
from .hla import (
    build_discriminating_kmer_index as build_discriminating_kmer_index,
)
from .hla import (
    count_allele_reads_from_bam as count_allele_reads_from_bam,
)
from .hla import (
    count_allele_reads_from_sequences as count_allele_reads_from_sequences,
)
from .hla import (
    curated_immune_escape_genes as curated_immune_escape_genes,
)
from .hla import (
    fetch_imgt_hla_fasta as fetch_imgt_hla_fasta,
)
from .hla import (
    normalize_allele as normalize_allele,
)
from .hla import (
    profile_hla,
)
from .hla import (
    write_mhc_allele_status_json as write_mhc_allele_status_json,
)
from .hla_typing import infer_hla_candidates as infer_hla_candidates
from .hla_typing import load_hla_panel as load_hla_panel
from .models import (
    AnnotatedSv as AnnotatedSv,
)
from .models import (
    ClonalityResult as ClonalityResult,
)
from .models import (
    ClonalityRow as ClonalityRow,
)
from .models import (
    ClonalityVariantFit as ClonalityVariantFit,
)
from .models import (
    CopyNumberResult as CopyNumberResult,
)
from .models import (
    CopyNumberSegment as CopyNumberSegment,
)
from .models import (
    DepthBin,
    Purity,
    SvEvent,
    TumorProfile,
)
from .models import (
    HlaAlleleCall as HlaAlleleCall,
)
from .models import (
    HlaImmuneResult as HlaImmuneResult,
)
from .models import (
    ImmuneGeneDisruption as ImmuneGeneDisruption,
)
from .models import (
    RnaContextResult as RnaContextResult,
)
from .models import (
    ScreenResult as ScreenResult,
)
from .pipeline import Inputs, Settings, load_screen_yaml, run, screen
from .pipeline import integrate as integrate
from .pipeline import screen_dna as screen_dna
from .reads import depth_from_bams as depth_from_bams
from .reads import pileup_counts as pileup_counts
from .reads import read_qc
from .report import hla_expression, write_profile
from .report import purity_evidence as purity_evidence
from .report import summary_markdown as summary_markdown
from .rna import contextualize_rna, estimate_lineage
from .rna import expression_sensitivity as expression_sensitivity
from .rna import load_expression_tpm as load_expression_tpm
from .singlecell import CellData, profile_cells
from .singlecell import CellProfile as CellProfile
from .singlecell import load_cells as load_cells
from .sv import annotate_svs
from .sv import extract_sv_breakpoints as extract_sv_breakpoints
from .sv import parse_sv_vcf as parse_sv_vcf
from .sv import write_sv_annotations_tsv as write_sv_annotations_tsv
from .variants import Variant, read_variants
from .version import __version__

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
    "hla_expression",
    "load_screen_yaml",
    "profile_cells",
    "profile_cn",
    "profile_hla",
    "read_qc",
    "read_variants",
    "run",
    "screen",
    "write_profile",
]
