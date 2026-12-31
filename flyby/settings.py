"""Dependency-free settings shared by the command line and the profiler."""

from __future__ import annotations

from dataclasses import dataclass

BUILDS = ("GRCh37", "GRCh38")


@dataclass(frozen=True, slots=True, kw_only=True)
class Settings:
    """Analysis options shared by Python and the CLI."""

    assay: str = "wgs"
    preservation: str = "unknown"
    cell_min_alt: int = 1
    cell_min_vaf: float = 0.1
    deduplicate_umis: bool = True
    window_genes: int = 30
    bin_size: int = 1000000
    scan_depth: bool = True
    fit_mutations: bool = True
    infer_hla: bool = True
    include_class_ii: bool = False
    purity: float | None = None
    max_clonality_variants: int | None = None
    backend: str = "auto"
    min_purity: float = 0.10
    max_purity: float = 1.0
    purity_grid_points: int = 91
    min_ploidy: float = 1.2
    max_ploidy: float = 5.2
    ploidy_grid_points: int = 81
    segmentation_penalty: float | None = None
    min_segment_bins: int = 2
    wes_window_bp: int = 1000000
    inferred_sex: str | None = None
    rna_purity_prior: float | None = None
    rna_purity_weight: float = 0.08
    min_depth: int = 15
    min_alt: int = 2
    num_clusters: int = 10
    num_restarts: int = 5
    num_grid_points: int = 100
    max_iters: int = 200
    density: str = "beta-binomial"
    precision: float = 500.0
    dirichlet_alpha: float = 0.1
    error_rate: float = 0.001
    seed: int = 42
    min_sv_support: int = 2
    flank_bp: int = 250000
    cluster_window_bp: int = 5000000
    min_allele_reads: int = 20
    hla_min_reads: int = 3
    loh_dna_fraction_threshold: float = 0.18
    silenced_rna_fraction_threshold: float = 0.08
    silenced_tpm_threshold: float = 1.0
    rna_mode: str = "auto"
    rna_min_genes: int = 200
    cell_line_cutoff: float = 1.5
    read_limit: int = 50000
    germline_max_sites: int = 20000

    def __post_init__(self):
        if self.rna_mode not in {"auto", "markers", "trufflepig"}:
            raise ValueError("Expected RNA mode auto, markers or trufflepig")
        if self.inferred_sex not in (None, "XX", "XY", "unknown"):
            raise ValueError("Expected XX, XY or unknown")
        if not all(
            0 <= v <= 1
            for v in (self.cell_min_vaf, self.loh_dna_fraction_threshold, self.silenced_rna_fraction_threshold)
        ):
            raise ValueError("Fraction thresholds must be in [0, 1]")
        if (
            min(
                self.min_alt,
                self.min_depth,
                self.min_allele_reads,
                self.hla_min_reads,
                self.rna_min_genes,
                self.read_limit,
                self.germline_max_sites,
                self.flank_bp,
            )
            < 1
            or self.min_sv_support < 0
        ):
            raise ValueError("Invalid read support or size threshold")
