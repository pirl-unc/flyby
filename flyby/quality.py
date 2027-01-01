"""Sample identity, tumor signals and alternative explanations."""

from collections.abc import Sequence
from typing import Any

from .cn import AUTOSOMES
from .common import MAX_NORMAL_VAF
from .models import CopyNumberResult, Purity, RnaContextResult, SvEvent
from .variants import Variant

UNRESOLVED_SAMPLE = "Tumor identity unresolved. Normal tissue, low purity and a copy-neutral tumor can look similar."


def normal_signal(variants: Sequence[Variant]) -> tuple[dict[str, Any], list[str], list[Variant]]:
    """Describe recurrent tumor alleles in a separately measured normal."""
    warnings = []
    paired = [v for v in variants if v.usable and (v.normal_depth or 0) >= 15 and v.normal_alt is not None]
    shared = [v for v in paired if (v.normal_vaf or 0) >= MAX_NORMAL_VAF]
    private = [
        v
        for v in paired
        if (v.normal_vaf or 0) < MAX_NORMAL_VAF and (v.alt_count or 0) >= 3 and (v.vaf or 0) > 2 * (v.normal_vaf or 0)
    ]
    trace = [v for v in private if (v.normal_alt or 0) >= 2]
    expected = sum((v.normal_depth or 0) * (v.vaf or 0) for v in private)
    leakage = round(sum(v.normal_alt or 0 for v in private) / expected, 4) if len(private) >= 10 and expected else None
    if len(trace) >= 3 and (len(trace) >= 0.10 * len(private) or (len(trace) >= 10 and (leakage or 0) >= 0.004)):
        warnings.append(
            "Low-level tumor alleles recur in the normal. Check carryover, index sharing and alignment artifacts."
        )
    if shared:
        warnings.append(
            f"{len(shared)} variants have strong normal support. Check germline filtering and sample identity."
        )
    return {
        "paired_sites": len(paired),
        "strong_normal_support": len(shared),
        "trace_normal_sites": len(trace),
        "leakage_sites_evaluated": len(private),
        "normal_to_tumor_signal_ratio": leakage,
    }, warnings, private


def sample_qc(
    variants: Sequence[Variant],
    cn: CopyNumberResult | None,
    purity: Purity,
    rna: RnaContextResult | None,
    *,
    preservation: str,
    reads: dict[str, Any],
    sv_events: Sequence[SvEvent] = (),
    tumor_cluster: str | None = None,
) -> tuple[dict[str, Any], list[str]]:
    """Summarize evidence for a tumor and competing explanations. Never certify a sample benign."""
    normal_stats, warnings, private = normal_signal(variants)
    low = [v for v in variants if v.is_snv and v.vaf is not None and v.vaf < 0.1]
    damage = sum((v.ref, v.alt) in {("C", "T"), ("G", "A")} for v in low)
    if (preservation == "ffpe" and variants) or (len(low) >= 10 and damage / len(low) > 0.6):
        warnings.append("Review low-VAF C>T/G>A calls for fixation damage and strand bias.")
    for label, stats in reads.items():
        if stats.get("duplicate_fraction", 0) > 0.4:
            warnings.append(f"{label} has high duplicate content.")
        index = stats.get("index_totals", {})
        total = index.get("mapped", 0) + index.get("unmapped", 0)
        unmapped = index["unmapped"] / total if total else stats.get("unmapped_fraction", 0)
        if unmapped > 0.2:
            warnings.append(f"{label} has a high unmapped fraction.")
        if stats.get("low_mapq_fraction", 0) > 0.2:
            warnings.append(f"{label} has many low mapping quality reads.")
        if stats.get("adapter_reads", 0) > 0.05 * stats.get("primary_reads", 0):
            warnings.append(f"{label} has adapter sequence in over 5% of reads.")
        if stats.get("q20_fraction") is not None and stats["q20_fraction"] < 0.8:
            warnings.append(f"{label} has over 20% of bases below Q20.")
        if (
            stats.get("nonhuman_reads")
            or stats.get("unplaced_marker_matches")
            or any(stats.get("index_totals", {}).get("nonhuman_contigs", {}).values())
        ):
            warnings.append(f"{label} has nonhuman sequence matches. Review the reference and controls.")
        if stats.get("primary_reads") == 0:
            warnings.append(f"{label} has no primary reads.")
    if rna and rna.rna_purity_estimate is not None and purity.estimate is not None:
        if abs(rna.rna_purity_estimate - purity.estimate) > 0.25:
            warnings.append(
                "DNA purity and RNA content disagree by over 25 percentage points. Check admixture and sample identity."
            )
    if cn and purity.vaf_estimate and cn.purity_identifiable and abs(cn.purity - purity.vaf_estimate) > 0.25:
        warnings.append("Diploid VAF and CN purity estimates disagree. Review CN, subclonality and normal support.")
    segments = [s for s in cn.segments if s.chrom in AUTOSOMES] if cn else []
    altered = [
        s
        for s in segments
        if s.n_bins >= 10 and (abs(s.log2_ratio) >= 0.25 or (s.minor_baf is not None and s.minor_baf < 0.25))
    ]
    enough_cn = sum(s.n_bins for s in segments) >= 50 and len({s.chrom for s in segments}) >= 5
    signals = []
    if len(private) >= 5:
        signals.append("paired_somatic_snvs" if all(v.is_snv for v in private) else "paired_somatic_variants")
    private_svs = [e for e in sv_events if e.support_reads >= 3 and e.normal_support == 0]
    if private_svs:
        signals.append("paired_structural_variants")
    if altered:
        signals.append("copy_number_or_allelic_imbalance")
    if tumor_cluster:
        signals.append("candidate_tumor_cluster")
    if len(signals) >= 2:
        status = "multiple_tumor_signals"
    elif signals:
        status = "possible_tumor_signal"
    elif enough_cn and not private and not sv_events and normal_stats["paired_sites"] == len(variants):
        status = "no_clear_tumor_signal"
    elif sv_events or sum(v.usable and (v.normal_vaf or 0) < MAX_NORMAL_VAF for v in variants) >= 10:
        status = "unconfirmed_somatic_calls"
    else:
        status = "insufficient_evidence"
    if status in ("insufficient_evidence", "no_clear_tumor_signal", "unconfirmed_somatic_calls"):
        warnings.append(UNRESOLVED_SAMPLE)
    return {
        "sample_assessment": status,
        "signals": signals,
        **normal_stats,
        "low_vaf_snvs": len(low),
        "low_vaf_damage_pattern": damage,
        "altered_segments": len(altered),
        "read_qc": reads,
    }, warnings
