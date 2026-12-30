"""Immutable data models for ``ponder`` two-stage tumor genome and immune profiling."""

from __future__ import annotations

from dataclasses import asdict, dataclass, field
from typing import Any


@dataclass(frozen=True, slots=True)
class DepthBin:
    """Single genomic bin with tumor/normal read depth, GC fraction, and optional germline het BAF."""

    chrom: str
    start: int
    end: int
    tumor_depth: float
    normal_depth: float
    gc_fraction: float | None = None
    minor_baf: float | None = None
    n_het_snps: int = 0
    h1_depth: float | None = None
    h2_depth: float | None = None

    def to_dict(self) -> dict[str, Any]:
        return asdict(self)


@dataclass(frozen=True, slots=True)
class CopyNumberSegment:
    """Allele-specific copy-number segment (0-based half-open internally; written 1-based inclusive to TSV)."""

    chrom: str
    start: int
    end: int
    cn_major: int
    cn_minor: int
    cn_total: int
    log2_ratio: float
    minor_baf: float | None = None
    n_bins: int = 1
    loh: bool = False
    is_par: bool = False
    subclonal_cn: float | None = None

    def to_dict(self) -> dict[str, Any]:
        return asdict(self)


@dataclass(frozen=True, slots=True)
class CopyNumberResult:
    """Genome-wide copy-number, purity, ploidy, WGD, and sex-karyotype inference result."""

    purity: float
    ploidy: float
    wgd: bool
    inferred_sex: str
    segments: tuple[CopyNumberSegment, ...]
    excluded_zero_depth_bins: int = 0
    somatic_vaf_anchored: bool = False
    rna_purity_prior: float | None = None
    sv_breakpoint_hints_used: int = 0
    backend_used: str = "numpy"
    wall_seconds: float = 0.0

    def to_dict(self) -> dict[str, Any]:
        d = asdict(self)
        d["segments"] = [s.to_dict() for s in self.segments]
        return d


@dataclass(frozen=True, slots=True)
class SvEvent:
    """Normalized somatic structural variant breakpoint record."""

    sv_id: str
    chrom1: str
    pos1: int
    chrom2: str
    pos2: int
    svtype: str
    vaf: float | None = None
    support_reads: int = 0
    haplotype: str | None = None
    is_unmated: bool = False

    def to_dict(self) -> dict[str, Any]:
        return asdict(self)


@dataclass(frozen=True, slots=True)
class AnnotatedSv:
    """Structural variant reconciled against broad WGS copy number and immune/driver loci."""

    event: SvEvent
    left_cn: float | None = None
    right_cn: float | None = None
    delta_cn: float | None = None
    junction_copy_number: float | None = None
    sv_ccf: float | None = None
    cn_consistent: bool | None = None
    event_class: str = "simple"
    cluster_id: str | None = None
    affected_genes: tuple[str, ...] = ()
    immune_impact: str | None = None

    def to_dict(self) -> dict[str, Any]:
        d = asdict(self)
        d["event"] = self.event.to_dict()
        return d


@dataclass(frozen=True, slots=True)
class HlaAlleleCall:
    """Integrated DNA, RNA, CN, SNV, and SV status for a single typed MHC allele."""

    allele: str
    gene: str
    status: str  # intact | lost_dna | silenced_rna | mutated_dna | sv_disrupted_dna | unassessed
    dna_reads: int = 0
    normal_dna_reads: int = 0
    rna_reads: int = 0
    chr6p_cn_total: int | None = None
    chr6p_cn_minor: int | None = None
    somatic_variants: tuple[str, ...] = ()
    disrupting_svs: tuple[str, ...] = ()
    evidence_note: str = ""

    def to_dict(self) -> dict[str, Any]:
        return asdict(self)


@dataclass(frozen=True, slots=True)
class ImmuneGeneDisruption:
    """Integrated CN + SNV/indel + SV + RNA summary for a curated immune-evasion / APM locus."""

    gene: str
    category: str
    cn_major: int | None = None
    cn_minor: int | None = None
    cn_total: int | None = None
    loh: bool = False
    homozygous_deletion: bool = False
    somatic_variants: tuple[str, ...] = ()
    disrupting_svs: tuple[str, ...] = ()
    rna_tpm: float | None = None
    disrupted: bool = False
    summary: str = ""

    def to_dict(self) -> dict[str, Any]:
        return asdict(self)


@dataclass(frozen=True, slots=True)
class HlaImmuneResult:
    """Combined allele-specific HLA status and immune-evasion / APM assessment."""

    alleles: tuple[HlaAlleleCall, ...]
    immune_genes: tuple[ImmuneGeneDisruption, ...] = ()
    chr6p_mhc_loh: bool = False
    chr6p_mhc_minor_baf: float | None = None
    backend_used: str = "python"

    def to_vaxrank_mhc_allele_status(self) -> dict[str, Any]:
        """Serialize to Vaxrank's ``mhc_allele_status.json`` schema."""
        entries = []
        for a in self.alleles:
            entries.append(
                {
                    "allele": a.allele,
                    "gene": a.gene,
                    "status": a.status,
                    "dna_read_support": a.dna_reads,
                    "normal_dna_read_support": a.normal_dna_reads,
                    "rna_read_support": a.rna_reads,
                    "somatic_variants": list(a.somatic_variants),
                    "disrupting_svs": list(a.disrupting_svs),
                    "note": a.evidence_note,
                }
            )
        return {
            "schema": "openvax.mhc_allele_status.v1",
            "chr6p_mhc_loh": self.chr6p_mhc_loh,
            "chr6p_mhc_minor_baf": self.chr6p_mhc_minor_baf,
            "alleles": entries,
        }

    def to_dict(self) -> dict[str, Any]:
        return {
            "alleles": [a.to_dict() for a in self.alleles],
            "immune_genes": [g.to_dict() for g in self.immune_genes],
            "chr6p_mhc_loh": self.chr6p_mhc_loh,
            "chr6p_mhc_minor_baf": self.chr6p_mhc_minor_baf,
            "backend_used": self.backend_used,
        }


@dataclass(frozen=True, slots=True)
class ClonalityVariantFit:
    """Per-variant clonal/subclonal CCF assignment from Parakeet CAVI."""

    mutation_id: str
    sample_id: str
    cluster_id: int
    cellular_prevalence: float
    cellular_prevalence_std: float
    cluster_assignment_prob: float
    is_coding: bool = False

    def to_dict(self) -> dict[str, Any]:
        return asdict(self)


@dataclass(frozen=True, slots=True)
class ClonalityResult:
    """Parakeet CAVI clonality inference summary and per-variant assignments."""

    variants: tuple[ClonalityVariantFit, ...]
    elbo: float
    active_clusters: int
    converged: bool
    iterations: int
    coding_variants_included: int
    coding_variants_total: int
    fit_health: dict[str, Any] = field(default_factory=dict)
    backend_used: str = "numpy"
    wall_seconds: float = 0.0

    def to_dict(self) -> dict[str, Any]:
        return {
            "n_variants": len(self.variants),
            "elbo": self.elbo,
            "active_clusters": self.active_clusters,
            "converged": self.converged,
            "iterations": self.iterations,
            "coding_variants_included": self.coding_variants_included,
            "coding_variants_total": self.coding_variants_total,
            "fit_health": dict(self.fit_health),
            "backend_used": self.backend_used,
            "wall_seconds": self.wall_seconds,
        }


@dataclass(frozen=True, slots=True)
class RnaContextResult:
    """Lightweight Step 1 RNA deconvolution and immune-activity summary."""

    inferred_cancer_type: str | None = None
    rna_purity_estimate: float | None = None
    rna_purity_confidence: str = "low"
    is_cell_line_like: bool | None = None
    immune_infiltration_score: float | None = None
    stromal_score: float | None = None
    apm_expression_score: float | None = None
    gene_tpm: dict[str, float] = field(default_factory=dict)
    hla_rna_counts: dict[str, int] = field(default_factory=dict)
    donor_concordance: float | None = None
    source: str = "builtin"

    def to_dict(self) -> dict[str, Any]:
        return asdict(self)


@dataclass(frozen=True, slots=True)
class ScreenResult:
    """Step 1 fast preliminary assessment (runs before somatic calling, zero somatic VCF needed)."""

    patient_id: str
    cn_preliminary: CopyNumberResult | None = None
    hla_dna_counts: dict[str, int] = field(default_factory=dict)
    normal_hla_dna_counts: dict[str, int] = field(default_factory=dict)
    rna_context: RnaContextResult | None = None
    warnings: tuple[str, ...] = ()

    def to_dict(self) -> dict[str, Any]:
        return {
            "schema": "ponder.screen.v1",
            "patient_id": self.patient_id,
            "cn_preliminary": self.cn_preliminary.to_dict() if self.cn_preliminary else None,
            "hla_dna_counts": dict(self.hla_dna_counts),
            "normal_hla_dna_counts": dict(self.normal_hla_dna_counts),
            "rna_context": self.rna_context.to_dict() if self.rna_context else None,
            "warnings": list(self.warnings),
        }


@dataclass(frozen=True, slots=True)
class TumorProfile:
    """Step 2 comprehensive integrated tumor genome and immune-competence profile."""

    patient_id: str
    genome_build: str
    cn: CopyNumberResult
    hla_immune: HlaImmuneResult
    clonality: ClonalityResult | None = None
    annotated_svs: tuple[AnnotatedSv, ...] = ()
    rna_context: RnaContextResult | None = None
    tmb_coding_per_mb: float | None = None
    hrd_score: int | None = None
    warnings: tuple[str, ...] = ()

    def to_dict(self) -> dict[str, Any]:
        return {
            "schema": "ponder.tumor_profile.v1",
            "patient_id": self.patient_id,
            "genome_build": self.genome_build,
            "cn": self.cn.to_dict(),
            "hla_immune": self.hla_immune.to_dict(),
            "clonality": self.clonality.to_dict() if self.clonality else None,
            "annotated_svs": [s.to_dict() for s in self.annotated_svs],
            "rna_context": self.rna_context.to_dict() if self.rna_context else None,
            "tmb_coding_per_mb": self.tmb_coding_per_mb,
            "hrd_score": self.hrd_score,
            "warnings": list(self.warnings),
        }
