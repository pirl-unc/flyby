"""Conditional purity, per-mutation CCF and checks across assays for one specimen."""

from __future__ import annotations

import importlib
import math
from bisect import bisect_right
from collections import defaultdict
from collections.abc import Sequence
from itertools import islice

import numpy as np

from .cn import AUTOSOMES, NUCLEAR_CHROMS, is_par_interval, normal_cn_for_interval
from .common import MAX_NORMAL_VAF
from .models import ClonalityRow, CopyNumberResult, CopyNumberSegment, Purity, TumorProfile
from .quality import sample_qc as sample_qc
from .variants import Variant


def purity_snvs(variants: Sequence[Variant]) -> list[tuple[str, int, float]]:
    """Restrict the purity anchor to measured autosomal SNVs without strong normal support."""
    return [
        (v.chrom, v.pos, v.vaf)
        for v in variants
        if v.chrom in AUTOSOMES and v.is_snv and v.usable and v.vaf is not None and (v.normal_vaf or 0) < MAX_NORMAL_VAF
    ]


def estimate_purity(
    variants: Sequence[Variant],
    cn: CopyNumberResult | None = None,
    *,
    purity: float | None = None,
    assay: str = "wgs",
    preservation: str = "unknown",
) -> Purity:
    """Prefer explicit or identifiable CN estimates. Otherwise assume diploid, single-copy clonal SNVs."""
    if purity is not None and not 0 < purity <= 1:
        raise ValueError("purity must be a fraction in (0, 1]")
    vafs = [v for _, _, v in purity_snvs(variants) if 0 < v <= 0.55]
    n = len(vafs)
    unweighted = False
    if n < 10:
        explicit = [
            v.vaf
            for v in variants
            if v.is_snv
            and v.chrom in AUTOSOMES
            and v.depth is None
            and v.vaf is not None
            and 0 < v.vaf <= 0.55
            and (v.normal_vaf or 0) < MAX_NORMAL_VAF
        ]
        if len(explicit) >= 10:
            unweighted = True
            vafs = explicit
            n = len(vafs)
    # Upper quartile reduces the influence of a low-frequency tail but still assumes a clonal component.
    rough = round(min(1.0, 2 * float(np.quantile(vafs, 0.75))), 4) if n >= 10 else None
    if purity is not None:
        return Purity(purity, None, None, "supplied", n, rough)
    if cn and cn.purity_identifiable and not cn.purity_range:
        return Purity(cn.purity, None, None, "cn", n, rough)
    if cn and cn.purity_identifiable and cn.purity_range:
        return Purity(
            cn.purity,
            *cn.purity_range,
            "joint_cn" if cn.somatic_vaf_anchored or cn.rna_purity_prior else "cn",
            n,
            rough,
        )
    if rough and assay != "panel":
        margin = max(0.12, float(np.ptp(np.quantile(vafs, [0.25, 0.90])))) + 0.05 * math.sqrt(10 / n)
        margin += 0.1 * unweighted + 0.08 * (assay == "wes") + 0.05 * (preservation == "ffpe")
        return Purity(
            rough,
            round(max(0, rough - margin), 4),
            round(min(1, rough + margin), 4),
            "diploid_vaf_unweighted" if unweighted else "diploid_vaf",
            n,
            rough,
        )
    return Purity(n_snvs=n, vaf_estimate=rough)


class SegmentIndex:
    """Logarithmic lookup of disjoint genomic segments by VCF position."""

    def __init__(self, cn: CopyNumberResult | None):
        self._index(cn.segments if cn else ())

    @classmethod
    def from_segments(cls, segments):
        index = cls(None)
        index._index(segments)
        return index

    def _index(self, segments):
        self.by_chrom: dict[str, list[CopyNumberSegment]] = defaultdict(list)
        for s in segments:
            self.by_chrom[s.chrom].append(s)
        for group in self.by_chrom.values():
            group.sort(key=lambda s: s.start)
        self.starts = {c: [s.start for s in group] for c, group in self.by_chrom.items()}

    def find(self, v: Variant) -> CopyNumberSegment | None:
        group = self.by_chrom.get(v.chrom)
        if not group:
            return None
        i = bisect_right(self.starts[v.chrom], v.pos - 1) - 1
        return group[i] if i >= 0 and group[i].end >= v.pos else None


def mutation_context(v: Variant, index: SegmentIndex, sex: str, build: str) -> tuple[int, int, int, str]:
    seg = index.find(v)
    normal = 2 if v.chrom in AUTOSOMES else normal_cn_for_interval(v.chrom, v.pos - 1, v.pos, sex, build)
    if seg:
        return normal, seg.cn_major, seg.cn_minor, "segment"
    return normal, 1, int(normal == 2), "assumed_normal_cn"


def exclusion(
    v: Variant,
    normal: int,
    total: int,
    purity: float | None,
    sex: str,
    min_depth: int = 15,
    min_alt: int = 2,
    *,
    major: int | None = None,
    genome_build: str = "GRCh38",
) -> str:
    if (
        v.chrom not in NUCLEAR_CHROMS
        or not normal
        or (
            sex == "unknown"
            and v.chrom not in AUTOSOMES
            and not is_par_interval(v.chrom, v.pos - 1, v.pos, genome_build)
        )
    ):
        return "unresolved_ploidy"
    if not total:
        return "deleted_locus"
    if (v.normal_vaf or 0) >= MAX_NORMAL_VAF:
        return "normal_support"
    if v.vaf is None:
        return "no_allele_fraction"
    if not purity:
        return "no_dna_purity"
    if (v.depth or 0) < min_depth or (v.alt_count or 0) < min_alt:
        return "insufficient_counts"
    ceiling = purity * (major if major is not None else (total + 1) // 2) / (purity * total + (1 - purity) * normal)
    if v.vaf <= ceiling + 0.01:
        return ""
    tolerance = 3 * math.sqrt(ceiling * (1 - ceiling) / max(1, v.depth or 0))
    if v.vaf > ceiling + max(0.01, tolerance):
        return "vaf_cn_conflict"
    return ""


def clonality_rows(
    variants: Sequence[Variant],
    cn: CopyNumberResult | None,
    purity: Purity,
    *,
    sample_id: str,
    genome_build: str,
    min_depth: int = 15,
    min_alt: int = 2,
    inferred_sex: str | None = None,
) -> list[ClonalityRow]:
    """Keep all count-supported SNVs and indels by default."""
    rows = []
    index = SegmentIndex(cn)
    sex = cn.inferred_sex if cn else inferred_sex or "unknown"
    for v in variants:
        normal, major, minor, _ = mutation_context(v, index, sex, genome_build)
        if exclusion(
            v, normal, major + minor, purity.estimate, sex, min_depth, min_alt, major=major, genome_build=genome_build
        ):
            continue
        if v.depth and v.alt_count and purity.estimate:
            rows.append(
                ClonalityRow(
                    v.mutation_id,
                    sample_id,
                    v.depth - v.alt_count,
                    v.alt_count,
                    normal,
                    major,
                    minor,
                    purity.estimate,
                    v.coding,
                )
            )
    return rows


MUTATION_COLUMNS = (
    "chrom",
    "pos",
    "ref",
    "alt",
    "depth",
    "alt_count",
    "vaf",
    "normal_depth",
    "normal_alt",
    "coding",
    "effects",
    "rna_depth",
    "rna_alt",
    "read_bias",
    "mutation_id",
    "cn_source",
    "cn_total",
    "cn_major",
    "cn_minor",
    "cellular_prevalence_std",
    "normal_cn",
    "fit_status",
    "cluster_id",
    "ccf",
    "cluster_probability",
    "ccf_single_copy",
    "ccf_sensitivity_low",
    "ccf_sensitivity_high",
)


def mutation_rows(profile: TumorProfile):
    """Yield every passing variant with fit, exclusion reason and sensitivity to purity and multiplicity."""
    index = SegmentIndex(profile.cn)
    settings = profile.metadata.get("settings", {})
    sex = profile.cn.inferred_sex if profile.cn else settings.get("inferred_sex") or "unknown"
    fits = (
        {x.mutation_id: x for x in profile.clonality.variants if x.sample_id == profile.sample_id}
        if profile.clonality
        else {}
    )
    bias = profile.qc.get("snv_bias", {})
    no_fit = "outside_fit_budget" if settings.get("fit_mutations", True) else "fit_disabled"
    p = profile.purity
    for v in profile.mutations:
        normal, major, minor, source = mutation_context(v, index, sex, profile.genome_build)
        total = major + minor
        key = v.mutation_id
        fit = fits.get(key)
        reason = exclusion(
            v,
            normal,
            total,
            p.estimate,
            sex,
            settings.get("min_depth", 15),
            settings.get("min_alt", 2),
            major=major,
            genome_build=profile.genome_build,
        )
        check = bias.get(key)
        read_bias = (",".join(check["flags"]) or "none_flagged") if check else "unassessed"
        single = low = high = None
        if reason in ("", "insufficient_counts") and p.estimate and v.vaf is not None:
            lower = max(1e-6, p.lower if p.lower is not None else p.estimate)
            upper = p.upper or p.estimate
            single = round(min(1.0, v.vaf * (total + normal * (1 - p.estimate) / max(1e-6, p.estimate))), 4)
            low = round(min(1.0, v.vaf * (total + normal * (1 - upper) / max(1e-6, upper)) / max(1, major)), 4)
            high = round(min(1.0, v.vaf * (total + normal * (1 - lower) / lower)), 4)
        yield (
            v.chrom,
            v.pos,
            v.ref,
            v.alt,
            v.depth,
            v.alt_count,
            v.vaf,
            v.normal_depth,
            v.normal_alt,
            v.coding,
            ",".join(f"{g}:{e}" for g, e in v.effects) if v.effects else "",
            v.rna_depth,
            v.rna_alt,
            read_bias,
            key,
            source,
            total,
            major,
            minor,
            fit.cellular_prevalence_std if fit else None,
            normal,
            reason or ("fitted" if fit else no_fit),
            fit.cluster_id if fit else None,
            fit.cellular_prevalence if fit else None,
            fit.cluster_assignment_prob if fit else None,
            single,
            low,
            high,
        )


def mutation_table(profile: TumorProfile):
    """Yield named records for callers that need dictionaries."""
    for values in mutation_rows(profile):
        yield dict(zip(MUTATION_COLUMNS, values, strict=True))


def mutation_batches(profile: TumorProfile, batch_size: int = 8192):
    """Stream Arrow RecordBatches with a fixed, nullable schema, including all-null batches."""
    if batch_size < 1:
        raise ValueError("batch_size must be positive")
    pa = importlib.import_module("pyarrow")
    texts = {"chrom", "ref", "alt", "effects", "read_bias", "mutation_id", "cn_source", "fit_status"}
    floats = {
        "vaf",
        "cellular_prevalence_std",
        "ccf",
        "cluster_probability",
        "ccf_single_copy",
        "ccf_sensitivity_low",
        "ccf_sensitivity_high",
    }
    types = {**dict.fromkeys(texts, pa.string()), **dict.fromkeys(floats, pa.float64()), "coding": pa.bool_()}
    schema = pa.schema([(name, types.get(name, pa.int64())) for name in MUTATION_COLUMNS])
    rows = mutation_rows(profile)
    while chunk := list(islice(rows, batch_size)):
        arrays = [
            pa.array(values, type=field.type) for values, field in zip(zip(*chunk, strict=True), schema, strict=True)
        ]
        yield pa.RecordBatch.from_arrays(arrays, schema=schema)
