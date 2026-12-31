"""Record types and result containers for ``flyby`` tumor genome and immune profiling."""

from __future__ import annotations

from collections.abc import Mapping, Sequence
from dataclasses import asdict, dataclass, field
from typing import Any

from .common import canonical_chrom, read_count


@dataclass(frozen=True, slots=True)
class Variant:
    """One genomic allele, using a 1-based VCF position. Missing counts differ from zero."""

    chrom: str
    pos: int
    ref: str
    alt: str
    depth: int | None = None
    alt_count: int | None = None
    vaf: float | None = None
    normal_depth: int | None = None
    normal_alt: int | None = None
    coding: bool = False
    effects: tuple[tuple[str, str], ...] = ()
    rna_depth: int | None = None
    rna_alt: int | None = None

    def __post_init__(self) -> None:
        object.__setattr__(self, "chrom", canonical_chrom(self.chrom))
        object.__setattr__(self, "ref", self.ref.upper())
        object.__setattr__(self, "alt", self.alt.upper())
        if self.pos < 1 or not self.chrom or not self.ref or not self.alt or self.ref == self.alt:
            raise ValueError("Expected a distinct REF and ALT and a positive 1-based position")
        for depth, alt in (("depth", "alt_count"), ("normal_depth", "normal_alt"), ("rna_depth", "rna_alt")):
            d, a = getattr(self, depth), getattr(self, alt)
            if d is not None and type(d) is not int:
                d = read_count(d, depth)
                object.__setattr__(self, depth, d)
            if a is not None and type(a) is not int:
                a = read_count(a, alt)
                object.__setattr__(self, alt, a)
            if (d is not None and d < 0) or (a is not None and (d is None or not 0 <= a <= d)):
                raise ValueError("Expected 0 <= allele count <= depth")
        if self.vaf is None and self.depth and self.alt_count is not None:
            object.__setattr__(self, "vaf", self.alt_count / self.depth)
        if self.vaf is not None and not 0 <= self.vaf <= 1:
            raise ValueError("Invalid allele fraction")

    @property
    def mutation_id(self) -> str:
        return f"{self.chrom}:{self.pos}:{self.ref}:{self.alt}"

    @property
    def is_snv(self) -> bool:
        return len(self.ref) == len(self.alt) == 1

    @property
    def has_zero_tumor_support(self) -> bool:
        """Distinguish measured absence from a sites-only call."""
        return self.alt_count == 0 or self.vaf == 0

    @property
    def usable(self) -> bool:
        return (self.depth or 0) >= 15 and (self.alt_count or 0) >= 2 and self.vaf is not None

    @property
    def normal_vaf(self) -> float | None:
        if self.normal_depth and self.normal_alt is not None:
            return self.normal_alt / self.normal_depth
        return None

    def to_dict(self) -> dict[str, Any]:
        return asdict(self)


@dataclass(slots=True)
class CellData:
    """Cell-by-gene raw counts, dense NumPy or sparse, with optional cluster and gene annotations."""

    counts: Any
    cells: Sequence[str]
    genes: Sequence[str]
    clusters: Sequence[str] = ()
    positions: Mapping[str, tuple[str, int]] | None = None

    def to_dict(self) -> dict[str, Any]:
        """Retain the original matrix representation without densifying sparse data."""
        return dict(
            counts=self.counts,
            cells=list(self.cells),
            genes=list(self.genes),
            clusters=list(self.clusters),
            positions=self.positions,
        )


@dataclass(slots=True)
class CellProfile:
    candidate: str | None
    basis: str
    sizes: dict[str, int]
    assignments: dict[str, str]
    expression: list[dict[str, Any]]
    alleles: list[dict[str, Any]]
    windows: list[dict[str, Any]]
    variants: list[dict[str, Any]]
    markers: list[dict[str, Any]]

    candidates: tuple[str, ...] = ()
    shifted_clusters: tuple[str, ...] = ()
    membership: list[dict[str, Any]] = field(default_factory=list)

    def summary(self) -> dict[str, Any]:
        return {
            "candidate_tumor_clusters": self.candidates,
            "shifted_clusters": self.shifted_clusters,
            "candidate_tumor_cluster": self.candidate,
            "basis": self.basis,
            "cluster_sizes": self.sizes,
            "candidate_cell_fraction": sum(self.sizes[c] for c in self.candidates) / len(self.assignments)
            if self.candidates
            else None,
            "n_enriched_variants": sum(row["enriched"] for row in self.variants),
            "n_cnv_windows": len(self.windows),
            "hla": self.alleles,
        }

    def to_dict(self) -> dict[str, Any]:
        return asdict(self)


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
    purity_range: tuple[float, float] | None = None
    purity_identifiable: bool = True
    median_cn_scale: float | None = None
    depth_only_purity: float | None = None

    def to_dict(self) -> dict[str, Any]:
        d = asdict(self)
        if not self.purity_identifiable:
            d["scaling_assumption"] = d.pop("purity")
            d["purity"] = None
            d["scaling_ploidy"] = self.ploidy
            d["scaling_wgd"] = self.wgd
            d["ploidy"] = None
            d["wgd"] = None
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
    normal_support: int | None = None
    normal_vaf: float | None = None
    mate_id: str | None = None

    def __post_init__(self) -> None:
        object.__setattr__(self, "support_reads", read_count(self.support_reads, "SV support"))
        if self.normal_support is not None:
            object.__setattr__(self, "normal_support", read_count(self.normal_support, "normal SV support"))
        for fraction in (self.vaf, self.normal_vaf):
            if fraction is not None and not 0 <= fraction <= 1:
                raise ValueError("Invalid SV allele fraction")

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
    mate_cn: int | None = None

    def to_dict(self) -> dict[str, Any]:
        d = asdict(self)
        d["event"] = self.event.to_dict()
        return d


@dataclass(frozen=True, slots=True)
class HlaAlleleCall:
    """Integrated DNA, RNA, CN, SNV, and SV status for a single typed MHC allele."""

    allele: str
    gene: str
    status: str  # intact | lost_dna | silenced_rna | unassessed
    dna_reads: int | None = None
    normal_dna_reads: int | None = None
    rna_reads: int | None = None
    locus_cn_total: int | None = None
    locus_cn_minor: int | None = None
    somatic_variants: tuple[str, ...] = ()
    disrupting_svs: tuple[str, ...] = ()
    evidence_note: str = ""
    dna_fraction: float | None = None
    rna_fraction: float | None = None
    normal_fraction: float | None = None
    allele_copy_number: float | None = None
    inferred: bool = False

    @property
    def chr6p_cn_total(self):
        """Compatibility alias for locus_cn_total."""
        return self.locus_cn_total

    @property
    def chr6p_cn_minor(self):
        """Compatibility alias for locus_cn_minor."""
        return self.locus_cn_minor

    def to_dict(self) -> dict[str, Any]:
        return {**asdict(self), "chr6p_cn_total": self.locus_cn_total, "chr6p_cn_minor": self.locus_cn_minor}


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
    potential_disruption: bool = False
    expression: str = "unassessed"
    potential_loss_of_function: tuple[str, ...] = ()
    expressed_variants: tuple[str, ...] = ()
    relative_expression: float | None = None
    background_tpm: float | None = None
    tumor_tpm_rna_model: float | None = None
    tumor_tpm_equal_yield: float | None = None
    tpm_at_lower_purity: float | None = None
    tpm_at_upper_purity: float | None = None
    expected_bulk_dna_ratio: float | None = None
    tumor_cluster_log2_fold: float | None = None
    summary: str = ""

    @property
    def disrupted(self):
        """Compatibility alias for potential_disruption."""
        return self.potential_disruption

    def to_dict(self) -> dict[str, Any]:
        return {**asdict(self), "disrupted": self.potential_disruption}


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
        statuses = {"lost_dna": "lost", "intact": "retained", "silenced_rna": "silenced"}
        entries = [
            {
                "allele": a.allele,
                "status": statuses.get(a.status, "unknown") if not a.inferred else "unresolvable",
                "dna_copy_number": a.allele_copy_number if not a.inferred else None,
                "bulk_rna_allele_ratio": a.rna_fraction if not a.inferred else None,
                "assay_source": "flyby",
                "notes": a.evidence_note,
            }
            for a in self.alleles
        ]
        genes = [
            {
                "gene": g.gene,
                "dna_status": "disrupted" if g.disrupted else "unknown",
                "rna_ntpm": None,
                "assay_source": "flyby",
                "notes": g.summary,
            }
            for g in self.immune_genes
            if g.summary != "unassessed" and g.category in ("mhc1_apm", "mhc2_apm", "ifng_pathway")
        ]
        return {"schema": "vaxrank.mhc_allele_status.v1", "alleles": entries, "apm": {"genes": genes}}

    def to_dict(self) -> dict[str, Any]:
        return {
            "alleles": [a.to_dict() for a in self.alleles],
            "immune_genes": [g.to_dict() for g in self.immune_genes],
            "chr6p_mhc_loh": self.chr6p_mhc_loh,
            "chr6p_mhc_minor_baf": self.chr6p_mhc_minor_baf,
            "backend_used": self.backend_used,
        }


@dataclass(frozen=True, slots=True)
class ClonalityRow:
    """Single somatic variant input row for clonal deconvolution."""

    mutation_id: str
    sample_id: str
    ref_counts: int
    alt_counts: int
    normal_cn: int
    major_cn: int
    minor_cn: int
    purity: float
    is_coding: bool = False

    def __post_init__(self) -> None:
        object.__setattr__(self, "ref_counts", read_count(self.ref_counts, "REF count"))
        object.__setattr__(self, "alt_counts", read_count(self.alt_counts, "ALT count"))

    def to_dict(self) -> dict[str, Any]:
        return asdict(self)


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


@dataclass(slots=True)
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


@dataclass(slots=True)
class RnaContextResult:
    """Lightweight RNA deconvolution and immune-activity summary."""

    inferred_cancer_type: str | None = None
    rna_purity_estimate: float | None = None
    rna_purity_confidence: str = "low"
    is_cell_line_like: bool | None = None
    immune_infiltration_score: float | None = None
    stromal_score: float | None = None
    apm_expression_score: float | None = None
    gene_tpm: dict[str, float] = field(default_factory=dict)
    hla_rna_counts: dict[str, int] = field(default_factory=dict)
    cancer_type_hint: str | None = None
    source: str = "builtin"
    marker_scores: dict[str, float] = field(default_factory=dict)
    background_fractions: dict[str, float] = field(default_factory=dict)
    residual_fraction: float | None = None
    purity_range: tuple[float, float] | None = None
    warnings: tuple[str, ...] = ()
    provisional_hla_rna_counts: dict[str, int] = field(default_factory=dict)
    # One (depth, ALT) pair per observed site. Absent sites have no read evidence.
    variant_counts: dict[str, tuple[int, int]] = field(default_factory=dict)
    lineage: dict[str, Any] = field(default_factory=dict)
    hla_rna_libraries: dict[str, dict[str, int]] = field(default_factory=dict)
    analysis_mode: str | None = None
    analysis_min_genes: int | None = None
    analysis_cell_line_cutoff: float | None = None

    def to_dict(self) -> dict[str, Any]:
        return asdict(self)


@dataclass(slots=True)
class ScreenResult:
    """Fast preliminary assessment (runs before somatic calling, zero somatic VCF needed)."""

    patient_id: str
    cn_preliminary: CopyNumberResult | None = None
    hla_dna_counts: dict[str, int] = field(default_factory=dict)
    normal_hla_dna_counts: dict[str, int] = field(default_factory=dict)
    rna_context: RnaContextResult | None = None
    warnings: tuple[str, ...] = ()

    genome_build: str = "GRCh38"
    sample_id: str = "tumor"
    # A missing count is distinct from a missing allele in the genotype.
    typed_alleles: tuple[str, ...] = ()

    def to_dict(self) -> dict[str, Any]:
        return {
            "schema": "flyby.screen.v1",
            "sample_id": self.sample_id,
            "genome_build": self.genome_build,
            "patient_id": self.patient_id,
            "cn_preliminary": self.cn_preliminary.to_dict() if self.cn_preliminary else None,
            "typed_alleles": list(self.typed_alleles),
            "hla_dna_counts": dict(self.hla_dna_counts),
            "normal_hla_dna_counts": dict(self.normal_hla_dna_counts),
            "rna_context": self.rna_context.to_dict() if self.rna_context else None,
            "warnings": list(self.warnings),
        }


@dataclass(frozen=True, slots=True)
class Purity:
    """An explicitly conditional model range, not a calibrated confidence interval."""

    estimate: float | None = None
    lower: float | None = None
    upper: float | None = None
    method: str = "unresolved"
    n_snvs: int = 0
    vaf_estimate: float | None = None

    def to_dict(self) -> dict[str, Any]:
        return asdict(self)


@dataclass(slots=True)
class TumorProfile:
    """Comprehensive integrated tumor genome and immune-competence profile."""

    patient_id: str
    genome_build: str
    cn: CopyNumberResult | None
    hla_immune: HlaImmuneResult
    clonality: ClonalityResult | None = None
    annotated_svs: tuple[AnnotatedSv, ...] = ()
    rna_context: RnaContextResult | None = None
    sample_id: str = "tumor"
    assay: str = "wgs"
    preservation: str = "unknown"
    purity: Purity = field(default_factory=Purity)
    mutations: tuple[Variant, ...] = ()
    relative_depth: tuple[dict[str, Any], ...] = ()
    qc: dict[str, Any] = field(default_factory=dict)
    cells: CellProfile | None = None
    metadata: dict[str, Any] = field(default_factory=dict)
    warnings: tuple[str, ...] = ()

    def to_dict(self) -> dict[str, Any]:
        return {
            "schema": "flyby.tumor_profile.v1",
            "patient_id": self.patient_id,
            "genome_build": self.genome_build,
            "sample_id": self.sample_id,
            "assay": self.assay,
            "preservation": self.preservation,
            "purity": asdict(self.purity),
            "n_mutations": len(self.mutations),
            "n_relative_depth_bins": len(self.relative_depth),
            "qc": self.qc,
            "single_cell": self.cells.summary() if self.cells else None,
            "metadata": self.metadata,
            "cn": self.cn.to_dict() if self.cn else None,
            "hla_immune": self.hla_immune.to_dict(),
            "clonality": self.clonality.to_dict() if self.clonality else None,
            "annotated_svs": [s.to_dict() for s in self.annotated_svs],
            "rna_context": self.rna_context.to_dict() if self.rna_context else None,
            "warnings": list(self.warnings),
        }
