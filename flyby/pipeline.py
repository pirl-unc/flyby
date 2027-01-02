"""Profile a specimen from the available evidence or reuse measurements from a screen."""

from __future__ import annotations

from collections.abc import Callable, Mapping, Sequence
from dataclasses import asdict, dataclass, fields, replace
from pathlib import Path
from typing import Any

import yaml

from .clonality import fit_clonality, select_rows
from .cn import (
    load_depth_bins_json,
    profile_cn,
)
from .common import MAX_NORMAL_VAF, dump_yaml, open_text, read_count, validate_build, write_document
from .console import silent
from .evidence import clonality_rows, estimate_purity, purity_snvs, sample_qc
from .hla import count_allele_reads_from_bam, profile_hla, reconcile_rna_counts
from .hla_typing import cell_allele_counts, hla_from_alignments
from .loci import read_gene_bed
from .models import (
    CopyNumberResult,
    CopyNumberSegment,
    DepthBin,
    Purity,
    RnaContextResult,
    ScreenResult,
    SvEvent,
    TumorProfile,
)
from .quality import UNRESOLVED_SAMPLE
from .reads import (
    candidate_cell_snvs,
    depth_from_bams,
    germline_evidence,
    pileup_counts,
    read_qc,
    relative_depth,
    supplement_counts,
)
from .report import write_profile
from .rna import contextualize_rna, expression_sensitivity, load_expression_tpm, validated_tpm
from .settings import Settings
from .singlecell import CellData, load_cell_evidence, load_cells, profile_cells
from .sv import annotate_svs, extract_sv_breakpoints, parse_sv_vcf
from .variants import Variant, merge_variants, read_variants
from .version import __version__


def screen_dna(
    depth_bins: Sequence[DepthBin] | str | Path,
    *,
    patient_id: str = "SAMPLE",
    genome_build: str = "GRCh38",
    tumor_bam: str | Path | None = None,
    normal_bam: str | Path | None = None,
    allele_sequences: Mapping[str, str] | None = None,
    assay: str = "wgs",
    preservation: str = "unknown",
    backend: str = "auto",
) -> ScreenResult:
    """Fast DNA-only screening before somatic variant calling completes."""
    bins = load_depth_bins_json(depth_bins) if isinstance(depth_bins, (str, Path)) else tuple(depth_bins)
    cn_prelim = profile_cn(bins, genome_build=genome_build, backend=backend, assay=assay, preservation=preservation)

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
        genome_build=genome_build,
        cn_preliminary=cn_prelim,
        typed_alleles=tuple(allele_sequences or ()),
        hla_dna_counts=t_counts,
        normal_hla_dna_counts=n_counts,
        rna_context=None,
        warnings=tuple(warnings),
    )


def as_screen(profile: TumorProfile) -> ScreenResult:
    """Keep measured evidence for integration without promoting inferred HLA to a genotype."""
    typed = [a for a in profile.hla_immune.alleles if not a.inferred]
    return ScreenResult(
        patient_id=profile.patient_id,
        sample_id=profile.sample_id,
        genome_build=profile.genome_build,
        cn_preliminary=profile.cn,
        rna_context=profile.rna_context,
        typed_alleles=tuple(a.allele for a in typed),
        hla_dna_counts={a.allele: a.dna_reads for a in typed if a.dna_reads is not None},
        normal_hla_dna_counts={a.allele: a.normal_dna_reads for a in typed if a.normal_dna_reads is not None},
        warnings=profile.warnings,
    )


def screen(
    inputs: Inputs | None = None,
    settings: Settings | None = None,
    *,
    output_yaml: str | Path | None = None,
    **kwargs: Any,
) -> ScreenResult:
    """Use the same inputs and settings as run, skipping clonality and retaining reusable measurements."""
    # Historically a Python screen used a supplied sequence panel as the typed alleles.
    if kwargs.get("allele_sequences") and "typed_alleles" not in kwargs and not (inputs and inputs.typed_alleles):
        kwargs["typed_alleles"] = tuple(kwargs["allele_sequences"])
    kwargs["fit_mutations"] = False
    result = as_screen(run(inputs, settings, **kwargs))
    if output_yaml is not None:
        out = Path(output_yaml)
        out.parent.mkdir(parents=True, exist_ok=True)
        write_document(out, dump_yaml(result.to_dict()))
    return result


def load_screen_yaml(path: str | Path) -> ScreenResult:
    """Load Flyby's screened measurements, preserving unidentifiable CN scales."""
    with open_text(path) as f:
        data = yaml.load(f, Loader=getattr(yaml, "CSafeLoader", yaml.SafeLoader))
    if not isinstance(data, dict) or data.pop("schema", None) != "flyby.screen.v1":
        raise ValueError("Expected a flyby.screen.v1 YAML file")
    validate_build(data.get("genome_build", "GRCh38"))
    try:
        if raw := data.get("cn_preliminary"):
            raw["segments"] = tuple(CopyNumberSegment(**v) for v in raw["segments"])
            if raw.get("purity_range"):
                raw["purity_range"] = tuple(raw["purity_range"])
            if raw.get("purity") is None:
                raw["purity"] = raw.pop("scaling_assumption")
                raw["ploidy"] = raw.pop("scaling_ploidy", None) or raw.get("median_cn_scale") or 2.0
                raw["wgd"] = raw.pop("scaling_wgd", False)
                raw["purity_identifiable"] = False
            data["cn_preliminary"] = CopyNumberResult(**raw)
        if rna := data.get("rna_context"):
            rna["warnings"] = tuple(rna.get("warnings", ()))
            if rna.get("purity_range"):
                rna["purity_range"] = tuple(rna["purity_range"])
            counts = rna.get("variant_counts", {})
            for pair in counts.values():
                if not (
                    isinstance(pair, list)
                    and len(pair) == 2
                    and all(type(n) is int for n in pair)
                    and 0 <= pair[1] <= pair[0]
                ):
                    raise ValueError("Expected [depth, ALT] for each screened RNA variant")
            rna["variant_counts"] = {k: tuple(v) for k, v in counts.items()}
            data["rna_context"] = RnaContextResult(**rna)
        typed = data.get("typed_alleles", [])
        if not isinstance(typed, list) or not all(isinstance(a, str) and a.strip() for a in typed):
            raise ValueError("Expected a list of typed alleles in the screen")
        data["typed_alleles"] = tuple(typed)
        data["warnings"] = tuple(data.get("warnings", ()))
        return ScreenResult(**data)
    except (TypeError, KeyError, AttributeError) as exc:
        raise ValueError(f"Malformed Flyby screen: {exc}") from exc


@dataclass(frozen=True, slots=True, kw_only=True)
class Inputs:
    """Evidence sources for one specimen. Coordinates must share a build."""

    patient_id: str = "SAMPLE"
    sample_id: str = "tumor"
    genome_build: str = "GRCh38"
    depth_bins: Sequence[DepthBin] | str | Path | None = None
    tumor_bam: str | Path | None = None
    normal_bam: str | Path | None = None
    rna_bam: str | Path | None = None
    targets: str | Path | None = None
    germline_vcf: str | Path | None = None
    background_tpm: Mapping[str, float] | str | Path | None = None
    cell_reference: str | Path | None = None
    cell_targets: str | Path | None = None
    cell_layer: str | None = None
    cluster_col: str | None = None
    somatic_vcf: str | Path | None = None
    coding_vcf: str | Path | None = None
    variants: Sequence[Variant] = ()
    rna_vcf: str | Path | None = None
    rna_sample: str | None = None
    gene_bed: str | Path | None = None
    reference_filename: str | Path | None = None
    tumor_sample: str | None = None
    normal_sample: str | None = None
    sv_vcf: str | Path | None = None
    sv_events: Sequence[SvEvent] | None = None
    expression_tpm: Mapping[str, float] | str | Path | None = None
    cancer_type_hint: str | None = None
    screen_result: ScreenResult | None = None
    rna_context: RnaContextResult | None = None
    typed_alleles: Sequence[str] = ()
    hla_dna_counts: Mapping[str, int] | None = None
    normal_hla_dna_counts: Mapping[str, int] | None = None
    hla_rna_counts: Mapping[str, int] | Mapping[str, Mapping[str, int]] | None = None
    allele_sequences: Mapping[str, str] | None = None
    hla_fasta: str | Path | None = None
    cells: CellData | str | Path | None = None
    cell_evidence: str | Path | None = None
    cell_bam: str | Path | None = None
    tumor_cluster: str | None = None
    reference_cluster: str | None = None
    reads: str | Path | None = None
    adapter_sequences: Sequence[str] = ()
    contaminant_fasta: str | Path | None = None
    nonhuman_contigs: Mapping[str, str] | None = None


def run(
    inputs: Inputs | None = None,
    settings: Settings | None = None,
    *,
    output_dir: str | Path | None = None,
    progress: Callable[[str], None] = silent,
    **kwargs: Any,
) -> TumorProfile:
    """Profile one specimen. Flat keywords override the corresponding Inputs or Settings fields."""
    names = {f.name for f in fields(Settings)}
    settings = replace(settings or Settings(), **{k: v for k, v in kwargs.items() if k in names})
    if inputs is None and isinstance(kwargs.get("screen_result"), ScreenResult):
        kwargs.setdefault("genome_build", kwargs["screen_result"].genome_build)
    inputs = replace(inputs or Inputs(), **{k: v for k, v in kwargs.items() if k not in names})
    return _profile(inputs, settings, output_dir, progress)


def _metadata(src: Inputs, cfg: Settings):
    metadata = {
        "version": __version__,
        "settings": asdict(cfg),
        "selectors": {
            f.name: getattr(src, f.name)
            for f in fields(src)
            if f.name
            in {
                "tumor_sample",
                "normal_sample",
                "rna_sample",
                "cluster_col",
                "cell_layer",
                "reference_cluster",
                "tumor_cluster",
                "cancer_type_hint",
            }
        },
        "resources": [
            k
            for k in (
                "targets",
                "reference_filename",
                "gene_bed",
                "hla_fasta",
                "allele_sequences",
                "cell_reference",
                "cell_targets",
                "contaminant_fasta",
                "nonhuman_contigs",
            )
            if getattr(src, k) is not None
        ],
        "backend": cfg.backend,
        "inputs": [
            k
            for k, v in (
                ("tumor_bam", src.tumor_bam),
                ("normal_bam", src.normal_bam),
                ("rna_bam", src.rna_bam),
                ("cells", src.cells),
                ("cell_bam", src.cell_bam),
                ("depth_bins", src.depth_bins),
                ("expression", src.expression_tpm),
                ("somatic_vcf", src.somatic_vcf),
                ("coding_vcf", src.coding_vcf),
                ("variants", src.variants or None),
                ("sv_vcf", src.sv_vcf),
                ("sv_events", src.sv_events),
                ("germline_vcf", src.germline_vcf),
                ("rna_vcf", src.rna_vcf),
                ("cell_evidence", src.cell_evidence),
                ("screen", src.screen_result),
                ("background_tpm", src.background_tpm),
                ("rna_context", src.rna_context),
                ("typed_alleles", src.typed_alleles or None),
                ("hla_dna_counts", src.hla_dna_counts),
                ("normal_hla_dna_counts", src.normal_hla_dna_counts),
                ("hla_rna_counts", src.hla_rna_counts),
                ("reads", src.reads),
            )
            if v is not None
        ],
    }
    return metadata


def _somatic_calls(src: Inputs, cfg: Settings, paths: Mapping, warnings: list[str], rna: RnaContextResult | None):
    events = tuple(src.sv_events or ())
    if src.sv_vcf:
        events = parse_sv_vcf(
            src.sv_vcf, min_support=cfg.min_sv_support, tumor_sample=src.tumor_sample, normal_sample=src.normal_sample
        )
        if not events:
            warnings.append("No supported structural variants in the VCF. Check read support fields and filters.")
    calls = list(src.variants)
    for path, coding in ((src.somatic_vcf, False), (src.coding_vcf, True)):
        if path:
            calls.extend(
                read_variants(
                    path,
                    tumor_sample=src.tumor_sample,
                    normal_sample=src.normal_sample,
                    coding=coding,
                    shared_rna_sample=src.rna_sample if src.rna_vcf and Path(path).samefile(src.rna_vcf) else None,
                )
            )
    mutations = merge_variants(calls)
    # Transcript observations can arrive before DNA. Never use them as a DNA call set.
    rna_counts = dict(rna.variant_counts) if rna else {}
    if src.rna_vcf:
        measured = {}
        skipped = 0
        for call in merge_variants(read_variants(src.rna_vcf, tumor_sample=src.rna_sample)):
            if call.depth is None or call.alt_count is None:
                skipped += 1
                continue
            measured[call.mutation_id] = (call.depth, call.alt_count)
        if skipped or not measured:
            warnings.append(
                f"RNA VCF yielded {len(measured):,} measured sites. {skipped:,} alleles lacked counts. "
                "Check FORMAT/AD or DP and AF."
            )
        if measured and mutations and not any(v.mutation_id in measured for v in mutations):
            warnings.append("No RNA VCF alleles matched DNA calls. Check specimen, build and allele normalization.")
        rna_counts.update(measured)
    bias: dict[str, dict[str, Any]] = {}
    if mutations and (paths or rna_counts):
        mutations = supplement_counts(
            mutations,
            src.tumor_bam,
            src.normal_bam,
            src.rna_bam,
            rna_counts=rna_counts,
            reference_filename=src.reference_filename,
            bias=bias,
        )
    if (src.somatic_vcf or src.coding_vcf) and not mutations:
        warnings.append("No passing small variants in supplied VCF.")
    for v in mutations:
        if v.rna_depth is not None and v.rna_alt is not None:
            rna_counts[v.mutation_id] = (v.rna_depth, v.rna_alt)
    if rna_counts or src.rna_vcf or src.rna_bam:
        rna = replace(
            rna or RnaContextResult(source="rna_alignment" if src.rna_bam else "rna_variants"),
            variant_counts=rna_counts,
        )
    return events, mutations, bias, rna


def _copy_number(
    src: Inputs,
    cfg: Settings,
    bins: Sequence[DepthBin] | None,
    mutations: Sequence[Variant],
    events: Sequence[SvEvent],
    rna: RnaContextResult | None,
    warnings: list[str],
):
    anchors = purity_snvs(mutations) if bins is not None else []
    prior = rna.rna_purity_estimate if rna and rna.rna_purity_confidence in {"medium", "high"} else None
    if cfg.rna_purity_prior is not None:
        prior = cfg.rna_purity_prior
    cn = None
    if bins is not None:
        cn = profile_cn(
            bins,
            assay=cfg.assay,
            preservation=cfg.preservation,
            genome_build=src.genome_build,
            somatic_vafs=anchors,
            sv_breakpoints=extract_sv_breakpoints(events),
            rna_purity_prior=prior,
            backend=cfg.backend,
            min_purity=cfg.purity or cfg.min_purity,
            max_purity=cfg.purity or cfg.max_purity,
            purity_grid_points=1 if cfg.purity else cfg.purity_grid_points,
            min_ploidy=cfg.min_ploidy,
            max_ploidy=cfg.max_ploidy,
            ploidy_grid_points=cfg.ploidy_grid_points,
            inferred_sex=cfg.inferred_sex,
            segmentation_penalty=cfg.segmentation_penalty,
            min_segment_bins=cfg.min_segment_bins,
            wes_window_bp=cfg.wes_window_bp,
            rna_purity_weight=cfg.rna_purity_weight,
        )
        if cn.depth_only_purity is not None and abs(cn.depth_only_purity - cn.purity) > 0.25:
            warnings.append(
                "Depth-only and joint purity disagree by over 25 percentage points. Review scaling and allele balance."
            )
        if cn.excluded_zero_depth_bins:
            warnings.append(f"{cn.excluded_zero_depth_bins} bins have zero normal coverage.")
        if not cn.purity_identifiable and cfg.purity is None:
            warnings.append(
                "CN does not resolve purity. Integer copy numbers depend on the reported scaling assumption."
            )
        if not any(seg.minor_baf is not None for seg in cn.segments):
            warnings.append(
                "No BAF evidence. Major/minor copy counts assume a balanced split and cannot resolve copy-neutral LOH."
            )
    elif src.screen_result and src.screen_result.cn_preliminary:
        cn = src.screen_result.cn_preliminary
        warnings.append("Using preliminary segments. Supply depth bins to refit CN with new evidence.")
    estimate = estimate_purity(mutations, cn, purity=cfg.purity, assay=cfg.assay, preservation=cfg.preservation)
    if estimate.method.startswith("diploid_vaf"):
        warnings.append("VAF purity assumes clonal diploid SNVs. CN changes or subclones can bias this estimate.")
    if mutations and not estimate.estimate:
        warnings.append("No defensible DNA purity. Mutation counts are retained without absolute CCF.")
    if mutations and cn is None:
        warnings.append("No matched CN. Clonality assumes normal copy number.")
    return cn, estimate


def _fit_mutations(
    src: Inputs,
    cfg: Settings,
    mutations: Sequence[Variant],
    cn: CopyNumberResult | None,
    estimate: Purity,
    warnings: list[str],
):
    rows = clonality_rows(
        mutations,
        cn,
        estimate,
        min_depth=cfg.min_depth,
        min_alt=cfg.min_alt,
        inferred_sex=cfg.inferred_sex,
        sample_id=src.sample_id,
        genome_build=src.genome_build,
    )
    coding_total = sum(r.is_coding for r in rows)
    selected = select_rows(rows, cfg.max_clonality_variants)
    if len(selected) < len(rows):
        warnings.append("Explicit fit budget applied. All variants remain in mutations.tsv.")
    fit = None
    if rows and cfg.fit_mutations:
        fit = fit_clonality(
            selected,
            backend=cfg.backend,
            num_clusters=cfg.num_clusters,
            num_restarts=cfg.num_restarts,
            num_grid_points=cfg.num_grid_points,
            max_iters=cfg.max_iters,
            density=cfg.density,
            precision=cfg.precision,
            dirichlet_alpha=cfg.dirichlet_alpha,
            error_rate=cfg.error_rate,
            seed=cfg.seed,
            coding_variants_total=coding_total,
        )
        warnings.extend(fit.fit_health["warnings"])
    return fit


def _cells(
    src: Inputs, cfg: Settings, panel: Mapping, loci: Mapping, mutations: Sequence[Variant], warnings: list[str]
):
    sc = None
    if src.cells is not None:
        matrix = (
            load_cells(src.cells, layer=src.cell_layer, cluster_col=src.cluster_col)
            if isinstance(src.cells, (str, Path))
            else src.cells
        )
        if loci:
            matrix = replace(
                matrix, positions={**(matrix.positions or {}), **{g: (c, start) for g, (c, start, _) in loci.items()}}
            )
        cv, ch = load_cell_evidence(src.cell_evidence) if src.cell_evidence else ({}, {})
        if src.cell_bam:
            ids = set(matrix.cells)
            if panel and not ch:
                ch = cell_allele_counts(
                    src.cell_bam,
                    panel,
                    ids,
                    genome_build=src.genome_build,
                    backend=cfg.backend,
                    gene_intervals=loci,
                    reference_filename=src.reference_filename,
                )

            if src.cell_reference:
                discovered = candidate_cell_snvs(
                    src.cell_bam,
                    src.cell_reference,
                    ids,
                    targets=src.cell_targets,
                    min_alt=cfg.cell_min_alt,
                    min_vaf=cfg.cell_min_vaf,
                    deduplicate_umis=cfg.deduplicate_umis,
                )
                for cell, observations in discovered.items():
                    cv.setdefault(cell, {}).update(observations)
                warnings.append(
                    "Cell RNA mismatches can reflect editing, germline variants or mapping errors. Confirm with DNA."
                )
            for cell, sites in pileup_counts(
                src.cell_bam,
                mutations,
                by_cell=True,
                deduplicate_umis=cfg.deduplicate_umis,
                reference_filename=src.cell_reference or src.reference_filename,
            ).items():
                if cell in ids:
                    cv.setdefault(cell, {}).update(sites)
        sc = profile_cells(
            matrix,
            variants=cv,
            hla=ch,
            tumor_cluster=src.tumor_cluster,
            reference_cluster=src.reference_cluster,
            window_genes=cfg.window_genes,
            min_alt=cfg.cell_min_alt,
            min_vaf=cfg.cell_min_vaf,
            known_sites=[
                v.mutation_id
                for v in mutations
                if not v.has_zero_tumor_support and (v.normal_vaf or 0) < MAX_NORMAL_VAF
            ],
        )
        if not sc.candidate:
            warnings.append("Tumor cluster unresolved. Supply a control cluster, somatic evidence or a reviewed label.")
        if sc.windows:
            warnings.append("Single-cell copy shifts are relative RNA signals, confounded by cell type.")
    return sc


def _profile(
    src: Inputs, cfg: Settings, output_dir: str | Path | None, progress: Callable[[str], None] = silent
) -> TumorProfile:
    progress("Checking specimen inputs")
    patient_id = src.patient_id
    if output_dir and Path(output_dir).exists() and (not Path(output_dir).is_dir() or any(Path(output_dir).iterdir())):
        raise ValueError(f"Use an empty output directory to avoid mixing runs: {output_dir}")
    if src.genome_build not in {"GRCh37", "GRCh38"}:
        raise ValueError("Expected GRCh37 or GRCh38")
    if cfg.assay not in {"wgs", "wes", "panel"} or cfg.preservation not in {"unknown", "ffpe", "frozen", "fresh"}:
        raise ValueError("Unsupported assay or preservation")
    if cfg.max_clonality_variants is not None and cfg.max_clonality_variants < 1:
        raise ValueError("Expected a positive fit budget")
    if cfg.purity is not None and not 0 < cfg.purity <= 1:
        raise ValueError("purity must be in (0, 1]")
    if previous := src.screen_result:
        prior_sample = previous.sample_id
        if src.sample_id == "tumor":
            src = replace(src, sample_id=prior_sample)
        elif prior_sample != "tumor" and src.sample_id != prior_sample:
            raise ValueError("Screen and run sample IDs differ")
        if patient_id == "SAMPLE":
            patient_id = previous.patient_id
        if src.genome_build != previous.genome_build:
            raise ValueError("Screen and run genome builds differ")
        if patient_id != previous.patient_id:
            raise ValueError("Screen and run patients differ")
    if not any(
        x is not None
        for x in (
            src.depth_bins,
            src.tumor_bam,
            src.normal_bam,
            src.rna_bam,
            src.rna_vcf,
            src.somatic_vcf,
            src.coding_vcf,
            src.sv_vcf,
            src.expression_tpm,
            src.screen_result,
            src.rna_context,
            src.cells,
            src.reads,
            src.hla_dna_counts,
            src.normal_hla_dna_counts,
            src.hla_rna_counts,
        )
    ) and not (src.variants or src.sv_events or src.typed_alleles):
        raise ValueError("Provide DNA, RNA, variants, cells, reads or HLA evidence")
    if src.cells is None and (src.cell_evidence or src.cell_bam or src.tumor_cluster or src.reference_cluster):
        raise ValueError("Cell evidence requires a cell expression matrix")
    if src.sv_vcf and src.sv_events:
        raise ValueError("Provide SV events or an SV VCF")
    if src.targets and (not src.tumor_bam or src.depth_bins is not None):
        raise ValueError("BED targets require tumor alignments without precomputed bins")
    # Reassess tumor identity with the new evidence, retaining measurement warnings.
    warnings = [w for w in src.screen_result.warnings if w != UNRESOLVED_SAMPLE] if src.screen_result else []
    metadata = _metadata(src, cfg)
    paths = {
        name: path
        for name, path in (("normal", src.normal_bam), ("tumor", src.tumor_bam), ("rna", src.rna_bam))
        if path
    }
    if src.rna_bam and any(path and Path(src.rna_bam).samefile(path) for path in (src.tumor_bam, src.normal_bam)):
        raise ValueError("RNA and DNA alignments are the same file")
    if (
        src.rna_vcf
        and any(path and Path(src.rna_vcf).samefile(path) for path in (src.somatic_vcf, src.coding_vcf))
        and (not src.rna_sample or not src.tumor_sample or src.rna_sample in {src.tumor_sample, src.normal_sample})
    ):
        raise ValueError("For a shared DNA and RNA VCF, select distinct --tumor-sample and --rna-sample columns")
    if src.normal_bam and src.tumor_bam and Path(src.normal_bam).samefile(src.tumor_bam):
        raise ValueError("Tumor and normal BAM are the same file")
    if paths or src.reads or src.cell_bam:
        progress("Measuring read quality")
    read_stats = {
        name: read_qc(
            path,
            nonhuman_contigs=src.nonhuman_contigs,
            contaminant_fasta=src.contaminant_fasta,
            adapter_sequences=src.adapter_sequences,
            limit=cfg.read_limit,
            reference_filename=src.reference_filename,
        )
        for name, path in {**paths, "reads": src.reads, "cells": src.cell_bam}.items()
        if path
    }
    for label, stats in read_stats.items():
        absent = set(src.nonhuman_contigs or {}) - set(stats["index_totals"].get("nonhuman_contigs", {}))
        if absent:
            warnings.append(f"{label} lacks indexed decoy counts for {', '.join(sorted(absent))}.")
    if read_stats and not (src.nonhuman_contigs or src.contaminant_fasta):
        warnings.append("Nonhuman sequence not assessed. Provide labelled decoys or a contaminant FASTA.")
    if cfg.assay != "wgs":
        warnings.append("Capture coverage is uneven. Treat CN and purity as provisional.")
    bins = load_depth_bins_json(src.depth_bins) if isinstance(src.depth_bins, (str, Path)) else src.depth_bins
    relative = []
    if bins is None and src.tumor_bam and cfg.scan_depth:
        progress("Checking DNA coverage")
        if cfg.assay != "wgs" and not src.targets:
            warnings.append("Capture CN requires paired depth bins or matched BAMs plus capture BED.")
        elif src.normal_bam:
            bins = depth_from_bams(
                src.tumor_bam,
                src.normal_bam,
                targets=src.targets,
                bin_size=cfg.bin_size,
                reference_filename=src.reference_filename,
            )
        else:
            relative = relative_depth(
                src.tumor_bam, cfg.bin_size, targets=src.targets, reference_filename=src.reference_filename
            )
            warnings.append("Unmatched depth is relative. Absolute copy number and LOH are unresolved.")
    concordance = {}
    if src.germline_vcf:
        if not src.normal_bam or not src.tumor_bam or not bins:
            raise ValueError("Germline BAF requires matched alignments and callable depth bins")
        progress("Comparing germline alleles")
        bins, concordance = germline_evidence(
            bins,
            src.germline_vcf,
            src.normal_bam,
            src.tumor_bam,
            src.rna_bam,
            max_sites=cfg.germline_max_sites,
            reference_filename=src.reference_filename,
        )
        for key in ("tumor", "rna"):
            stats = concordance.get(key, {})
            if stats.get("opposite", 0) >= 3 and stats["opposite"] / stats["normal_homozygotes"] > 0.05:
                warnings.append(
                    f"Opposite homozygotes in {key} and normal. Verify specimen identity before interpretation."
                )
    if src.rna_sample and not src.rna_vcf:
        raise ValueError("RNA sample selector requires an RNA VCF")
    if src.cell_targets and not src.cell_reference:
        raise ValueError("Cell targets require a cell reference")
    if src.cell_reference and not src.cell_bam:
        raise ValueError("Cell reference requires a cell BAM")
    rna = src.rna_context or (src.screen_result.rna_context if src.screen_result else None)
    expression = src.expression_tpm
    if expression is None and rna and rna.gene_tpm:
        # Explicit precomputed contexts retain their original model. A screen is a
        # reusable measurement, so changed analysis settings must take effect.
        requested = (cfg.rna_mode, cfg.rna_min_genes, cfg.cell_line_cutoff)
        previous_fit = (rna.analysis_mode, rna.analysis_min_genes, rna.analysis_cell_line_cutoff)
        if (src.cancer_type_hint and src.cancer_type_hint != rna.cancer_type_hint) or (
            src.rna_context is None and requested != previous_fit
        ):
            expression = rna.gene_tpm
            if not src.cancer_type_hint:
                src = replace(src, cancer_type_hint=rna.cancer_type_hint)
    if expression is not None:
        progress("Analyzing RNA expression")
        prior_rna = rna
        rna = contextualize_rna(
            expression,
            min_genes=cfg.rna_min_genes,
            rna_mode=cfg.rna_mode,
            cell_line_cutoff=cfg.cell_line_cutoff,
            cancer_type_hint=src.cancer_type_hint,
            genome_build=src.genome_build,
            backend=cfg.backend,
        )
        if prior_rna:
            rna = replace(
                rna,
                hla_rna_counts=prior_rna.hla_rna_counts,
                hla_rna_libraries=prior_rna.hla_rna_libraries,
                provisional_hla_rna_counts=prior_rna.provisional_hla_rna_counts,
                variant_counts=prior_rna.variant_counts,
            )
            warnings = [w for w in warnings if w not in prior_rna.warnings]
            if src.rna_context:
                warnings.append("Recomputed RNA context from supplied expression. Retained prior HLA measurements.")
    if rna:
        warnings.extend(rna.warnings)
    if src.somatic_vcf or src.coding_vcf or src.sv_vcf or src.variants:
        progress("Integrating variant evidence")
    events, mutations, bias, rna = _somatic_calls(src, cfg, paths, warnings, rna)
    if bins or mutations:
        progress("Estimating copy number and purity" if bins else "Estimating purity")
    cn, estimate = _copy_number(src, cfg, bins, mutations, events, rna, warnings)
    loci = read_gene_bed(src.gene_bed) if src.gene_bed else {}
    annotated = annotate_svs(
        events,
        cn,
        flank_bp=cfg.flank_bp,
        cluster_window_bp=cfg.cluster_window_bp,
        genome_build=src.genome_build,
        purity=estimate.estimate,
        gene_intervals=loci,
    )
    if cfg.fit_mutations and mutations:
        progress(f"Checking clonality for {len(mutations)} mutations")
    fit = _fit_mutations(src, cfg, mutations, cn, estimate, warnings)
    dna = (
        src.hla_dna_counts
        if src.hla_dna_counts is not None
        else (src.screen_result.hla_dna_counts if src.screen_result else {})
    )
    normal = (
        src.normal_hla_dna_counts
        if src.normal_hla_dna_counts is not None
        else (src.screen_result.normal_hla_dna_counts if src.screen_result else {})
    )
    libraries = rna.hla_rna_libraries if rna else {}
    trans: Mapping[str, int] = rna.hla_rna_counts if rna else {}
    if src.hla_rna_counts is not None:
        raw: Mapping[str, Any] = src.hla_rna_counts
        if any(isinstance(v, Mapping) for v in raw.values()):
            if not all(isinstance(v, Mapping) for v in raw.values()):
                raise ValueError("Expected named libraries of allele counts")
            libraries = {name: {a: read_count(n, "HLA RNA count") for a, n in lib.items()} for name, lib in raw.items()}
        else:
            libraries, trans = {}, {a: read_count(n, "HLA RNA count") for a, n in raw.items()}
    saved = src.screen_result.typed_alleles if src.screen_result else ()
    conflicts: list[str] = []
    library_alleles = set()
    warnings = [w for w in warnings if not w.startswith("Discordant HLA RNA libraries for ")]
    if libraries:
        trans, rows, conflicts = reconcile_rna_counts(
            libraries, cfg.min_allele_reads, typed_alleles=src.typed_alleles or (*saved, *dna, *normal)
        )
        library_alleles = {row["allele"] for row in rows}
        if conflicts:
            warnings.append(
                f"Discordant HLA RNA libraries for {', '.join(conflicts)}. "
                "Withheld pooled imbalance and silencing calls. Check library identity and mapping bias."
            )
    # Reuse even completely unmeasured alleles. A new explicit genotype
    # supersedes the screen. Otherwise include any newly measured loci.
    measured = sorted(set(dna) | set(normal) | set(trans) | library_alleles)
    alleles = tuple(src.typed_alleles or dict.fromkeys((*saved, *measured)))
    inferred = False
    supplied = {"tumor": bool(dna), "normal": bool(normal), "rna": bool(trans or libraries)}
    hla_paths = {k: path for k, path in paths.items() if not supplied.get(k)}
    if src.cell_bam:
        hla_paths["cells"] = src.cell_bam
    panel = {}
    hla_backend = "supplied"
    if hla_paths and (cfg.infer_hla or alleles):
        progress("Measuring HLA evidence")
        counted, panel, notes, hla_backend = hla_from_alignments(
            hla_paths,
            alleles,
            src.allele_sequences,
            fasta=src.hla_fasta,
            wes=cfg.assay == "wes",
            min_reads=cfg.hla_min_reads,
            include_class_ii=cfg.include_class_ii,
            genome_build=src.genome_build,
            backend=cfg.backend,
            gene_intervals=loci,
            reference_filename=src.reference_filename,
        )
        warnings.extend(notes)
        if not alleles and panel:
            alleles = tuple(panel)
            inferred = True
        dna = dna or counted.get("tumor", {})
        normal = normal or counted.get("normal", {})
        if not libraries:
            trans = trans or counted.get("rna", {})
    if not alleles and not hla_paths and rna and rna.provisional_hla_rna_counts:
        # Keep counts from a blind RNA search provisional across a YAML round trip.
        trans = rna.provisional_hla_rna_counts
        alleles = tuple(trans)
        inferred = True
    hla = profile_hla(
        alleles,
        cn_result=cn,
        variants=mutations,
        inferred=inferred,
        gene_intervals=loci,
        purity=estimate.estimate,
        backend_used=hla_backend,
        min_allele_reads=cfg.min_allele_reads,
        loh_dna_fraction_threshold=cfg.loh_dna_fraction_threshold,
        silenced_rna_fraction_threshold=cfg.silenced_rna_fraction_threshold,
        silenced_tpm_threshold=cfg.silenced_tpm_threshold,
        dna_counts=dna,
        normal_dna_counts=normal,
        rna_counts=trans,
        gene_tpm=rna.gene_tpm if rna else None,
        annotated_svs=annotated,
        genome_build=src.genome_build,
    )
    if inferred and trans and sum(trans.values()) < cfg.min_allele_reads:
        warnings.append("Few discriminating RNA reads. HLA candidates cannot resolve genotype or allele loss.")
    if trans or libraries or src.hla_rna_counts is not None:
        rna = replace(
            rna or RnaContextResult(source="rna_allele_counts"),
            hla_rna_libraries=libraries,
            hla_rna_counts={a.allele: a.rna_reads for a in hla.alleles if not a.inferred and a.rna_reads is not None},
            provisional_hla_rna_counts={
                a.allele: a.rna_reads for a in hla.alleles if a.inferred and a.rna_reads is not None
            },
        )
    if src.cells is not None:
        progress("Analyzing single-cell evidence")
    sc = _cells(src, cfg, panel, loci, mutations, warnings)
    background = {}
    if src.background_tpm is not None:
        if not rna or not rna.gene_tpm:
            raise ValueError("Background expression requires bulk tumor RNA TPM")
        background = (
            load_expression_tpm(src.background_tpm)
            if isinstance(src.background_tpm, (str, Path))
            else validated_tpm(src.background_tpm)
        )
        warnings.append("DNA-based TPM scenarios assume equal RNA yield per cell and a representative background.")
    cluster_folds = {g["gene"]: g["log2_fold"] for g in sc.expression if g["cluster"] == sc.candidate} if sc else {}
    hla = replace(
        hla,
        immune_genes=expression_sensitivity(hla.immune_genes, background, estimate, rna, cluster_folds=cluster_folds),
    )
    qc, notes = sample_qc(
        mutations,
        cn,
        estimate,
        rna,
        preservation=cfg.preservation,
        reads=read_stats,
        sv_events=events,
        tumor_cluster=sc.candidate if sc else None,
    )
    warnings.extend(notes)
    alignment_note = "RNA alignments provide read evidence. Add gene TPM for bulk expression and composition."
    if rna and rna.gene_tpm:
        warnings = [w for w in warnings if w != alignment_note]
    elif src.rna_bam:
        warnings.append(alignment_note)
    if rna and (src.rna_bam or src.rna_vcf or rna.variant_counts):
        covered = sum(bool(v.rna_depth) for v in mutations)
        qc["rna_support"] = {
            "dna_sites": len(mutations),
            "covered": covered,
            "with_alt": sum((v.rna_alt or 0) >= 2 for v in mutations),
        }
        if mutations and not covered:
            warnings.append("No measured RNA counts at DNA calls. Check coordinates, build and assay coverage.")
    if libraries:
        qc["hla_rna_conflicts"] = conflicts
    qc["germline_comparison"] = concordance
    qc["snv_bias"] = bias
    if flagged := sum(bool(values["flags"]) for values in bias.values()):
        warnings.append(f"{flagged} of {len(bias)} sampled SNVs have one-sided ALT support or read-end bias.")
    metadata["backends_used"] = {
        "hla": hla.backend_used,
        "cn": cn.backend_used if cn else None,
        "clonality": fit.backend_used if fit else None,
    }
    profile = TumorProfile(
        patient_id=patient_id,
        sample_id=src.sample_id,
        genome_build=src.genome_build,
        assay=cfg.assay,
        preservation=cfg.preservation,
        cn=cn,
        purity=estimate,
        hla_immune=hla,
        clonality=fit,
        mutations=mutations,
        relative_depth=tuple(relative),
        annotated_svs=annotated,
        rna_context=rna,
        cells=sc,
        qc=qc,
        metadata=metadata,
        warnings=tuple(dict.fromkeys(warnings)),
    )
    if output_dir:
        progress("Writing specimen reports")
        write_profile(profile, output_dir)
    return profile


integrate = run
