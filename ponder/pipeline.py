"""Two-stage orchestration API: Step 1 (``screen``) and Step 2 (``integrate``)."""

from __future__ import annotations

from collections.abc import Mapping, Sequence
from pathlib import Path

import yaml

from .clonality import build_clonality_rows, fit_clonality, write_clonality_tsv
from .cn import (
    load_depth_bins_json,
    load_somatic_snv_vafs,
    profile_cn,
    write_cn_segments_tsv,
    write_purity_evidence_json,
)
from .hla import count_allele_reads_from_bam, profile_hla, write_mhc_allele_status_json
from .models import (
    AnnotatedSv,
    ClonalityResult,
    DepthBin,
    RnaContextResult,
    ScreenResult,
    SvEvent,
    TumorProfile,
)
from .rna import contextualize_rna, load_expression_tpm
from .sv import annotate_svs, extract_sv_breakpoints, parse_sv_vcf, write_sv_annotations_tsv


def screen_dna(
    depth_bins: Sequence[DepthBin] | str | Path,
    *,
    patient_id: str = "SAMPLE",
    genome_build: str = "GRCh38",
    tumor_bam: str | Path | None = None,
    normal_bam: str | Path | None = None,
    allele_sequences: Mapping[str, str] | None = None,
    backend: str = "auto",
) -> ScreenResult:
    """Step 1A: fast DNA-only screening before somatic variant calling completes."""
    bins = load_depth_bins_json(depth_bins) if isinstance(depth_bins, (str, Path)) else tuple(depth_bins)
    cn_prelim = profile_cn(bins, genome_build=genome_build, backend=backend)

    t_counts: dict[str, int] = {}
    n_counts: dict[str, int] = {}
    if tumor_bam is not None and allele_sequences:
        t_counts, _ = count_allele_reads_from_bam(
            tumor_bam, allele_sequences, genome_build=genome_build, backend=backend
        )
    if normal_bam is not None and allele_sequences:
        n_counts, _ = count_allele_reads_from_bam(
            normal_bam, allele_sequences, genome_build=genome_build, backend=backend
        )

    warnings: list[str] = []
    if cn_prelim.excluded_zero_depth_bins > 0:
        warnings.append(f"excluded_{cn_prelim.excluded_zero_depth_bins}_zero_normal_depth_bins")

    return ScreenResult(
        patient_id=patient_id,
        cn_preliminary=cn_prelim,
        hla_dna_counts=t_counts,
        normal_hla_dna_counts=n_counts,
        rna_context=None,
        warnings=tuple(warnings),
    )


def screen(
    *,
    patient_id: str = "SAMPLE",
    depth_bins: Sequence[DepthBin] | str | Path | None = None,
    expression_tpm: Mapping[str, float] | str | Path | None = None,
    tumor_bam: str | Path | None = None,
    normal_bam: str | Path | None = None,
    rna_bam: str | Path | None = None,
    allele_sequences: Mapping[str, str] | None = None,
    cancer_type_hint: str | None = None,
    genome_build: str = "GRCh38",
    backend: str = "auto",
    output_yaml: str | Path | None = None,
) -> ScreenResult:
    """Step 1: fast early screening over DNA depth/BAF and/or RNA expression (zero somatic VCF needed)."""
    dna_res = (
        screen_dna(
            depth_bins,
            patient_id=patient_id,
            genome_build=genome_build,
            tumor_bam=tumor_bam,
            normal_bam=normal_bam,
            allele_sequences=allele_sequences,
            backend=backend,
        )
        if depth_bins is not None
        else None
    )
    rna_ctx = (
        contextualize_rna(
            expression_tpm,
            rna_bam=rna_bam,
            allele_sequences=allele_sequences,
            cancer_type_hint=cancer_type_hint,
            genome_build=genome_build,
            backend=backend,
        )
        if expression_tpm is not None
        else None
    )

    result = ScreenResult(
        patient_id=patient_id,
        cn_preliminary=dna_res.cn_preliminary if dna_res else None,
        hla_dna_counts=dna_res.hla_dna_counts if dna_res else {},
        normal_hla_dna_counts=dna_res.normal_hla_dna_counts if dna_res else {},
        rna_context=rna_ctx,
        warnings=dna_res.warnings if dna_res else (),
    )
    if output_yaml is not None:
        out = Path(output_yaml)
        out.parent.mkdir(parents=True, exist_ok=True)
        out.write_text(yaml.safe_dump(result.to_dict(), sort_keys=False), encoding="utf-8")
    return result


def integrate(
    *,
    depth_bins: Sequence[DepthBin] | str | Path,
    patient_id: str = "SAMPLE",
    sample_id: str = "tumor",
    genome_build: str = "GRCh38",
    somatic_vcf: str | Path | None = None,
    coding_vcf: str | Path | None = None,
    sv_vcf: str | Path | None = None,
    sv_events: Sequence[SvEvent] | None = None,
    typed_alleles: Sequence[str] = (),
    hla_dna_counts: Mapping[str, int] | None = None,
    normal_hla_dna_counts: Mapping[str, int] | None = None,
    hla_rna_counts: Mapping[str, int] | None = None,
    expression_tpm: Mapping[str, float] | str | Path | None = None,
    screen_result: ScreenResult | None = None,
    rna_context: RnaContextResult | None = None,
    max_clonality_variants: int = 2500,
    backend: str = "auto",
    output_dir: str | Path | None = None,
) -> TumorProfile:
    """Step 2: comprehensive somatic integration of CN/LOH, SVs, clonality, RNA context, and HLA/immune state.

    Combines Step 1 DNA/RNA priors with somatic SNVs/indels and structural variants,
    optionally writing Vaxrank-native artifacts (``cn_segments.tsv``, ``clonality.tsv``,
    ``mhc_allele_status.json``, ``purity_evidence.json``, ``sv_annotations.tsv``, and
    ``tumor_state.yaml``) to ``output_dir``.
    """
    bins = load_depth_bins_json(depth_bins) if isinstance(depth_bins, (str, Path)) else tuple(depth_bins)

    resolved_rna = rna_context or (screen_result.rna_context if screen_result else None)
    full_tpm: dict[str, float] = {}
    if expression_tpm is not None:
        raw_tpm = load_expression_tpm(expression_tpm) if isinstance(expression_tpm, (str, Path)) else expression_tpm
        full_tpm = {k.upper(): float(v) for k, v in raw_tpm.items()}
        if resolved_rna is None:
            resolved_rna = contextualize_rna(full_tpm, genome_build=genome_build, backend=backend)
    elif resolved_rna is not None:
        full_tpm = dict(resolved_rna.gene_tpm)

    # Parse SVs early so their breakpoints guide CN segmentation boundaries.
    parsed_svs: tuple[SvEvent, ...] = tuple(sv_events) if sv_events is not None else ()
    if not parsed_svs and sv_vcf is not None and Path(sv_vcf).is_file():
        parsed_svs = parse_sv_vcf(sv_vcf)
    sv_breaks = extract_sv_breakpoints(parsed_svs) if parsed_svs else None

    # Extract somatic SNV VAFs to anchor joint purity/ploidy estimation.
    somatic_vafs = (
        load_somatic_snv_vafs(somatic_vcf) if somatic_vcf is not None and Path(somatic_vcf).is_file() else None
    )
    rna_prior = (
        resolved_rna.rna_purity_estimate
        if resolved_rna is not None and resolved_rna.rna_purity_confidence in ("medium", "high")
        else None
    )

    cn_res = profile_cn(
        bins,
        genome_build=genome_build,
        somatic_vafs=somatic_vafs,
        rna_purity_prior=rna_prior,
        sv_breakpoints=sv_breaks,
        backend=backend,
    )

    annotated_svs: tuple[AnnotatedSv, ...] = (
        annotate_svs(parsed_svs, cn_res, genome_build=genome_build) if parsed_svs else ()
    )

    clonality_res: ClonalityResult | None = None
    if somatic_vcf is not None and Path(somatic_vcf).is_file():
        rows, _coding_inc, coding_tot = build_clonality_rows(
            somatic_vcf,
            cn_res,
            sample_id=sample_id,
            coding_vcf=coding_vcf,
            max_variants=max_clonality_variants,
            genome_build=genome_build,
        )
        if rows:
            clonality_res = fit_clonality(
                rows,
                backend=backend,
                coding_variants_total=coding_tot,
            )

    dna_c = dict(hla_dna_counts or (screen_result.hla_dna_counts if screen_result else {}))
    n_dna_c = dict(normal_hla_dna_counts or (screen_result.normal_hla_dna_counts if screen_result else {}))
    rna_c = dict(hla_rna_counts or (resolved_rna.hla_rna_counts if resolved_rna else {}))

    hla_res = profile_hla(
        typed_alleles,
        cn_result=cn_res,
        dna_counts=dna_c,
        normal_dna_counts=n_dna_c,
        rna_counts=rna_c,
        somatic_vcf=somatic_vcf,
        annotated_svs=annotated_svs,
        gene_tpm=full_tpm,
        genome_build=genome_build,
        backend_used=cn_res.backend_used,
    )

    # Approximate coding TMB (assuming ~35 Mb CDS footprint when coding_vcf is provided).
    tmb_coding: float | None = None
    if clonality_res is not None and clonality_res.coding_variants_total > 0:
        tmb_coding = round(clonality_res.coding_variants_total / 35.0, 3)

    warnings: list[str] = []
    if clonality_res is not None and not clonality_res.fit_health.get("healthy", True):
        warnings.extend(clonality_res.fit_health.get("warnings", ()))

    profile = TumorProfile(
        patient_id=patient_id,
        genome_build=genome_build,
        cn=cn_res,
        hla_immune=hla_res,
        clonality=clonality_res,
        annotated_svs=annotated_svs,
        rna_context=resolved_rna,
        tmb_coding_per_mb=tmb_coding,
        warnings=tuple(warnings),
    )

    if output_dir is not None:
        out_root = Path(output_dir)
        out_root.mkdir(parents=True, exist_ok=True)
        write_cn_segments_tsv(cn_res, out_root / "cn_segments.tsv")
        write_purity_evidence_json(
            cn_res,
            out_root / "purity_evidence.json",
            patient_id=patient_id,
            rna_context=resolved_rna,
        )
        write_mhc_allele_status_json(hla_res, out_root / "mhc_allele_status.json")
        if annotated_svs:
            write_sv_annotations_tsv(annotated_svs, out_root / "sv_annotations.tsv")
        if clonality_res is not None:
            write_clonality_tsv(clonality_res, out_root / "clonality.tsv")
        (out_root / "tumor_state.yaml").write_text(
            yaml.safe_dump(profile.to_dict(), sort_keys=False),
            encoding="utf-8",
        )

    return profile
