"""Genome-wide and locus copy-number, purity, ploidy, WGD, and sex-karyotype inference.

Supports DNA-only profiling (depth + germline het-SNP BAF) and joint
somatic integration (anchoring purity/ploidy against somatic SNV VAF peaks,
optional RNA purity priors, and SV breakpoint segmentation hints). Handles male
hemizygous non-PAR ``chrX``/``chrY`` without spurious BAF fragmentation and scales
GRCh38/GRCh37 ``PAR1``/``PAR2`` intervals as diploid.
"""

from __future__ import annotations

import importlib
import itertools
import json
import math
import statistics
import time
from bisect import bisect_left
from collections.abc import Mapping, Sequence
from dataclasses import replace
from pathlib import Path
from typing import Any

import numpy as np

from .common import MAX_NORMAL_VAF, open_text, validate_build
from .common import canonical_chrom as canonical_chrom
from .models import CopyNumberResult, CopyNumberSegment, DepthBin

# 0-based half-open pseudoautosomal regions (PAR1 / PAR2) on GRCh38 and GRCh37.
GRCH38_PAR_REGIONS: dict[str, tuple[tuple[int, int], ...]] = {
    "chrX": ((10_000, 2_781_479), (155_701_382, 156_030_895)),
    "chrY": ((10_000, 2_781_479), (56_887_902, 57_217_415)),
}

GRCH37_PAR_REGIONS: dict[str, tuple[tuple[int, int], ...]] = {
    "chrX": ((60_000, 2_699_520), (154_931_043, 155_260_560)),
    "chrY": ((10_000, 2_649_520), (59_034_049, 59_363_566)),
}

AUTOSOMES: frozenset[str] = frozenset(f"chr{i}" for i in range(1, 23))
NUCLEAR_CHROMS: frozenset[str] = AUTOSOMES | frozenset({"chrX", "chrY"})

_COMPILED_CN_KERNELS: dict[tuple[str, str], Any] = {}


def is_par_interval(chrom: str, start: int, end: int, genome_build: str = "GRCh38") -> bool:
    """Return True when ``[start, end)`` lies predominantly inside GRCh38/GRCh37 PAR1 or PAR2."""
    c = canonical_chrom(chrom)
    table = GRCH38_PAR_REGIONS if validate_build(genome_build) == "GRCh38" else GRCH37_PAR_REGIONS
    regions = table.get(c)
    if not regions or end <= start:
        return False
    span = end - start
    overlap = sum(max(0, min(end, pe) - max(start, ps)) for ps, pe in regions)
    return overlap >= 0.5 * span


def normal_cn_for_interval(
    chrom: str,
    start: int,
    end: int,
    inferred_sex: str,
    genome_build: str = "GRCh38",
) -> int:
    """Return expected matched-normal copy number (2 diploid, 1 hemizygous, 0 female chrY)."""
    validate_build(genome_build)
    c = canonical_chrom(chrom)
    if c in AUTOSOMES:
        return 2
    if is_par_interval(c, start, end, genome_build=genome_build):
        return 2
    if c == "chrX":
        return 1 if inferred_sex == "XY" else 2
    if c == "chrY":
        return 1 if inferred_sex == "XY" else 0
    return 2


def resolve_array_backend(requested: str = "auto") -> str:
    """Select the fastest installed array backend (Parakeet or NumPy)."""
    if requested == "numpy":
        return "numpy"
    if requested.startswith("parakeet:") or requested in ("auto", "parakeet"):
        try:
            par = importlib.import_module("parakeet")
            avail = par.available_backends()
        except ImportError:
            if requested.startswith("parakeet"):
                raise RuntimeError("Parakeet backend requested, but parakeet is not installed") from None
            return "numpy"
        if requested.startswith("parakeet:"):
            sub = requested.split(":", 1)[1]
            if sub == "mps":
                sub = "metal"
            if avail.get(sub) != "ok":
                reason = avail.get(sub) or "unknown backend"
                hint = " Check the Metal device and install parakeet[metal]." if sub == "metal" else ""
                raise RuntimeError(f"Parakeet backend {sub!r} is unavailable: {reason}.{hint}")
            return f"parakeet:{sub}"
        for candidate in ("cuda", "openmp", "gcd", "threads", "c", "metal"):
            if avail.get(candidate) == "ok":
                return f"parakeet:{candidate}"
        if requested == "parakeet":
            raise RuntimeError(f"No working Parakeet backend found: {avail}")
    if requested != "auto":
        raise ValueError(f"Unknown backend {requested}")
    return "numpy"


def infer_sex_karyotype(bins: Sequence[DepthBin], genome_build: str = "GRCh38") -> str:
    """Infer genetic sex karyotype (``'XY'``, ``'XX'``, or ``'unknown'``) from matched-normal depth."""
    validate_build(genome_build)
    auto_depths = [b.normal_depth for b in bins if canonical_chrom(b.chrom) in AUTOSOMES and b.normal_depth > 0.0]
    if not auto_depths:
        return "unknown"
    auto_med = statistics.median(auto_depths)
    if auto_med <= 0.0:
        return "unknown"

    x_depths = [
        b.normal_depth
        for b in bins
        if canonical_chrom(b.chrom) == "chrX"
        and b.normal_depth > 0.0
        and not is_par_interval(b.chrom, b.start, b.end, genome_build=genome_build)
    ]
    y_depths = [
        b.normal_depth
        for b in bins
        if canonical_chrom(b.chrom) == "chrY"
        and not is_par_interval(b.chrom, b.start, b.end, genome_build=genome_build)
    ]
    x_ratio = (statistics.median(x_depths) / auto_med) if x_depths else None
    y_ratio = (statistics.median(y_depths) / auto_med) if y_depths else None

    if x_ratio is not None and x_ratio >= 0.85:
        return "XX"
    if y_ratio is not None and y_ratio >= 0.22:
        return "XY"
    if x_ratio is not None:
        return "XY" if x_ratio < 0.72 else "XX"
    if y_ratio is not None:
        # Some shards lack X and include the large unmappable block of Y.
        covered = sum(d / auto_med >= 0.22 for d in y_depths)
        if covered >= max(5, len(y_depths) * 0.25):
            return "XY"
        return "XX" if y_ratio < 0.12 else "unknown"
    return "unknown"


def load_depth_bins_json(path: str | Path) -> tuple[DepthBin, ...]:
    """Load depth + germline het-SNP BAF bins from a JSON file (list or ``{'bins': [...]}``)."""
    with open_text(path) as handle:
        payload = json.load(handle)
    raw_bins = payload["bins"] if isinstance(payload, dict) else payload
    out: list[DepthBin] = []
    for row in raw_bins:
        out.append(
            DepthBin(
                chrom=str(row["chrom"]),
                start=int(row["start"]),
                end=int(row["end"]),
                tumor_depth=float(row["tumor_depth"]),
                normal_depth=float(row["normal_depth"]),
                gc_fraction=float(row["gc_fraction"]) if row.get("gc_fraction") is not None else None,
                minor_baf=float(row["minor_baf"]) if row.get("minor_baf") is not None else None,
                n_het_snps=int(row.get("n_het_snps", 0)),
                h1_depth=float(row["h1_depth"]) if row.get("h1_depth") is not None else None,
                h2_depth=float(row["h2_depth"]) if row.get("h2_depth") is not None else None,
            )
        )
    return tuple(out)


def extract_vcf_ad_vaf(
    fmt_keys: Sequence[str], sample_vals: Sequence[str], alt_index: int = 1
) -> tuple[int | None, int | None, float | None]:
    """Extract ``(ref_count, alt_count, vaf)`` from a VCF sample FORMAT record."""
    idx_map = {k: i for i, k in enumerate(fmt_keys)}
    ref_c: int | None = None
    alt_c: int | None = None
    dp: int | None = None
    vaf: float | None = None

    if "DP" in idx_map and idx_map["DP"] < len(sample_vals):
        raw_dp = sample_vals[idx_map["DP"]]
        if raw_dp not in ("", "."):
            try:
                dp = int(raw_dp)
            except ValueError:
                dp = None

    if "AD" in idx_map and idx_map["AD"] < len(sample_vals):
        raw_ad = sample_vals[idx_map["AD"]]
        if raw_ad not in ("", "."):
            parts = raw_ad.split(",")
            if len(parts) > alt_index:
                try:
                    ref_c = int(parts[0])
                    alt_c = int(parts[alt_index])
                except ValueError:
                    ref_c, alt_c = None, None

    for af_key in ("VAF", "AF"):
        if af_key in idx_map and idx_map[af_key] < len(sample_vals):
            raw_af = sample_vals[idx_map[af_key]]
            if raw_af not in ("", "."):
                af_parts = raw_af.split(",")
                pick = af_parts[alt_index - 1] if len(af_parts) >= alt_index else "."
                try:
                    vaf = float(pick)
                except ValueError:
                    continue
                if not 0 <= vaf <= 1:
                    raise ValueError(f"Invalid VAF {vaf}")
                break

    if ref_c is None and alt_c is None and dp is not None and vaf is not None and dp > 0:
        alt_c = round(dp * vaf)
        ref_c = max(0, dp - alt_c)
    if vaf is None and ref_c is not None and alt_c is not None and (ref_c + alt_c) > 0:
        vaf = alt_c / (ref_c + alt_c)
    return ref_c, alt_c, vaf


def resolve_tumor_sample_column(
    header_samples: Sequence[str],
    *,
    tumor_sample: str | None = None,
    normal_sample: str | None = None,
) -> int:
    """Resolve the 0-based tumor sample index among VCF sample columns."""
    for name in (normal_sample, tumor_sample):
        if name and name not in header_samples:
            raise ValueError(f"Missing VCF sample {name!r}. Available samples: {', '.join(header_samples)}")
    if not header_samples:
        return 0
    if tumor_sample:
        return list(header_samples).index(tumor_sample)
    if len(header_samples) == 1:
        return 0
    if normal_sample:
        if normal_sample not in header_samples:
            raise ValueError("Missing normal sample")
        if len(header_samples) == 2:
            return 1 - list(header_samples).index(normal_sample)
    tumor_indices = [i for i, s in enumerate(header_samples) if "tumor" in s.lower() or "tumour" in s.lower()]
    if len(tumor_indices) == 1:
        return tumor_indices[0]
    candidates = [
        i for i, s in enumerate(header_samples) if not any(k in s.lower() for k in ("normal", "blood", "germline"))
    ]
    if len(candidates) == 1:
        return candidates[0]
    raise ValueError("Ambiguous multi-sample VCF. Specify tumor_sample or --tumor-sample.")


def load_somatic_snv_vafs(
    vcf_path: str | Path,
    *,
    min_depth: int = 15,
    max_snvs: int = 5000,
    tumor_sample: str | None = None,
    normal_sample: str | None = None,
) -> list[tuple[str, int, float]]:
    """Read PASS autosomal somatic SNV ``(chrom, pos, vaf)`` records for purity anchoring."""
    from .variants import read_variants

    records = [
        (v.chrom, v.pos, v.vaf)
        for v in read_variants(vcf_path, tumor_sample=tumor_sample, normal_sample=normal_sample)
        if v.chrom in AUTOSOMES
        and v.is_snv
        and v.vaf is not None
        and (v.depth or 0) >= min_depth
        and (v.alt_count or 0) >= 2
        and (v.normal_vaf or 0) < MAX_NORMAL_VAF
    ]
    if len(records) > max_snvs:
        step = len(records) / max_snvs
        records = [records[int(i * step)] for i in range(max_snvs)]
    return records


def gc_normalize_log2_ratios(bins: Sequence[DepthBin]) -> list[float]:
    """Compute autosomal-scaled and GC-corrected ``log2(tumor/normal)`` depth ratios."""
    autosomal = np.fromiter((canonical_chrom(b.chrom) in AUTOSOMES for b in bins), bool, count=len(bins))
    tumor = np.asarray([b.tumor_depth for b in bins], dtype=float)
    normal = np.asarray([b.normal_depth for b in bins], dtype=float)
    positive = (normal > 0) & (tumor > 0)
    selected = positive & autosomal
    if not selected.any():
        if not positive.any():
            return [0.0] * len(bins)
        selected = positive
    scale = np.median(normal[selected]) / np.median(tumor[selected])
    ratio = np.ones(len(bins))
    np.divide(tumor * scale, normal, out=ratio, where=positive)
    raw = np.log2(np.maximum(1e-4, ratio))
    raw[(normal > 0) & (tumor <= 0)] = -4.0

    gc = np.asarray([b.gc_fraction for b in bins], dtype=float)
    if np.isfinite(gc).any():
        buckets = np.rint(np.clip(gc, 0.20, 0.75) * 20)
        keys, bias = [], []
        for bucket in range(4, 16):
            mask = (buckets == bucket) & autosomal
            if np.count_nonzero(mask) >= 10:
                keys.append(bucket)
                bias.append(np.median(raw[mask]))
        if keys:
            raw -= np.nan_to_num(np.interp(gc * 20, keys, bias))
    center = np.median(raw[autosomal] if autosomal.any() else raw)
    return (raw - center).tolist()


def segment_chromosome_bins(
    bins: Sequence[DepthBin],
    log2rs: Sequence[float],
    *,
    ignore_baf: bool = False,
    sv_breakpoints: Sequence[int] = (),
    penalty: float = 0.08,
    min_bins: int = 2,
    max_gap_bp: int = 5_000_000,
) -> list[tuple[int, int]]:
    """Binary-segment sorted single-chromosome bins over ``(log2_ratio, minor_baf)`` with gap and SV hints."""
    n = len(bins)
    if n != len(log2rs) or min_bins < 1:
        raise ValueError("Expected one log2 ratio per bin and a positive minimum segment size")
    if n == 0:
        return []

    # Split at large unmapped gaps (centromeres / acrocentric gaps) and PAR boundaries first.
    hard_splits: set[int] = {0, n}
    for i in range(1, n):
        if bins[i].start - bins[i - 1].end >= max_gap_bp:
            hard_splits.add(i)

    starts = [b.start for b in bins]
    boost = np.ones(n + 1)
    for bp in sv_breakpoints:
        boost[bisect_left(starts, bp)] = 1.6

    # Reduction in residual sum of squares for every possible split.
    lr_sum = np.r_[0.0, np.cumsum(log2rs)]
    use_baf = not ignore_baf and any(b.minor_baf is not None for b in bins)
    if use_baf:
        baf = np.asarray([b.minor_baf for b in bins], dtype=float)
        baf_sum = np.r_[0.0, np.nancumsum(baf)]
        baf_n = np.r_[0, np.cumsum(np.isfinite(baf))]
    spans: list[tuple[int, int]] = []
    pending = list(itertools.pairwise(sorted(hard_splits)))
    while pending:
        lo, hi = pending.pop()
        if hi - lo >= 2 * min_bins:
            mids = np.arange(lo + min_bins, hi - min_bins + 1)
            left, right = mids - lo, hi - mids
            delta = (lr_sum[mids] - lr_sum[lo]) / left - (lr_sum[hi] - lr_sum[mids]) / right
            gains = left * right / (hi - lo) * delta**2
            if use_baf:
                nl, nr = baf_n[mids] - baf_n[lo], baf_n[hi] - baf_n[mids]
                diff = (baf_sum[mids] - baf_sum[lo]) / np.maximum(nl, 1) - (baf_sum[hi] - baf_sum[mids]) / np.maximum(
                    nr, 1
                )
                gains += 8 * nl * nr / np.maximum(nl + nr, 1) * diff**2
            gains *= boost[mids]
            best = int(gains.argmax())
            if gains[best] > penalty * max(1.0, math.log(hi - lo + 1)):
                mid = int(mids[best])
                pending.extend(((lo, mid), (mid, hi)))
                continue
        spans.append((lo, hi))
    return sorted(spans)


def cn_grid_loss_f64(
    ratio_pow2: Any,
    baf_obs: Any,
    has_baf: Any,
    weights: Any,
    purity_grid: Any,
    ploidy_grid: Any,
) -> Any:
    """Parakeet-compilable 2D ``[P, Q]`` purity/ploidy loss kernel over autosomal segments."""
    denom_mean = 2.0 * (1.0 - purity_grid) + purity_grid * ploidy_grid
    cn_tot = (ratio_pow2 * denom_mean - 2.0 * (1.0 - purity_grid)) / purity_grid
    cn_tot_pos = np.maximum(cn_tot, 0.0)
    cn_int = np.floor(cn_tot_pos + 0.5)
    neg_pen = np.maximum(-cn_tot, 0.0) * 4.0
    tot_err = (cn_tot_pos - cn_int) * (cn_tot_pos - cn_int) + neg_pen * neg_pen

    seg_denom = 2.0 * (1.0 - purity_grid) + purity_grid * cn_tot_pos
    cn_minor = (baf_obs * seg_denom - (1.0 - purity_grid)) / purity_grid
    cn_minor_clamped = np.minimum(np.maximum(cn_minor, 0.0), 0.5 * cn_int)
    minor_int = np.floor(cn_minor_clamped + 0.5)
    minor_neg = np.maximum(-cn_minor, 0.0) * 3.0
    minor_err = (cn_minor_clamped - minor_int) * (cn_minor_clamped - minor_int) + minor_neg * minor_neg

    rec_denom = np.maximum(2.0 * (1.0 - purity_grid) + purity_grid * cn_int, 1e-6)
    pred_baf = ((1.0 - purity_grid) + purity_grid * minor_int) / rec_denom
    baf_err = (baf_obs - pred_baf) * (baf_obs - pred_baf) * 12.0

    seg_loss = weights * (tot_err + has_baf * (minor_err + baf_err))
    total_loss = np.sum(seg_loss, axis=0)
    return total_loss


def cn_grid_loss_f32(
    ratio_pow2: Any,
    baf_obs: Any,
    has_baf: Any,
    weights: Any,
    purity_grid: Any,
    ploidy_grid: Any,
) -> Any:
    """Float32 variant of :func:`cn_grid_loss_f64` for Metal GPUs."""
    one = np.float32(1.0)
    two = np.float32(2.0)
    half = np.float32(0.5)
    zero = np.float32(0.0)
    denom_mean = two * (one - purity_grid) + purity_grid * ploidy_grid
    cn_tot = (ratio_pow2 * denom_mean - two * (one - purity_grid)) / purity_grid
    cn_tot_pos = np.maximum(cn_tot, zero)
    cn_int = np.floor(cn_tot_pos + half)
    neg_pen = np.maximum(-cn_tot, zero) * np.float32(4.0)
    tot_err = (cn_tot_pos - cn_int) * (cn_tot_pos - cn_int) + neg_pen * neg_pen

    seg_denom = two * (one - purity_grid) + purity_grid * cn_tot_pos
    cn_minor = (baf_obs * seg_denom - (one - purity_grid)) / purity_grid
    cn_minor_clamped = np.minimum(np.maximum(cn_minor, zero), half * cn_int)
    minor_int = np.floor(cn_minor_clamped + half)
    minor_neg = np.maximum(-cn_minor, zero) * np.float32(3.0)
    minor_err = (cn_minor_clamped - minor_int) * (cn_minor_clamped - minor_int) + minor_neg * minor_neg

    rec_denom = np.maximum(two * (one - purity_grid) + purity_grid * cn_int, np.float32(1e-5))
    pred_baf = ((one - purity_grid) + purity_grid * minor_int) / rec_denom
    baf_err = (baf_obs - pred_baf) * (baf_obs - pred_baf) * np.float32(12.0)

    seg_loss = weights * (tot_err + has_baf * (minor_err + baf_err))
    total_loss = np.sum(seg_loss, axis=0)
    return total_loss


def compile_cn_kernel(sub_backend: str, use_f32: bool) -> Any:
    """Compile and cache the Parakeet CN purity/ploidy kernel."""
    fn = cn_grid_loss_f32 if use_f32 else cn_grid_loss_f64
    key = (sub_backend, fn.__name__)
    cached = _COMPILED_CN_KERNELS.get(key)
    if cached is not None:
        return cached
    par = importlib.import_module("parakeet")
    compiled = par.jit(fn, backend=sub_backend)
    _COMPILED_CN_KERNELS[key] = compiled
    return compiled


def somatic_vaf_grid_penalty(
    raw_segments: Sequence[tuple[str, int, int, float, float | None, int, bool]],
    somatic_vafs: Sequence[tuple[str, int, float]],
    purity_vals: np.ndarray,
    ploidy_vals: np.ndarray,
) -> np.ndarray:
    """Score how well autosomal somatic SNV VAFs align with integer-multiplicity clonal states."""
    by_chrom: dict[str, list[tuple[int, int, float, float | None]]] = {}
    for chrom, start, end, lr, baf, _, _ in raw_segments:
        if chrom in AUTOSOMES:
            by_chrom.setdefault(chrom, []).append((start, end, lr, baf))
    for values in by_chrom.values():
        values.sort()
    matched_lr, matched_vaf, matched_baf = [], [], []
    for chrom_raw, pos, vaf in somatic_vafs:
        rows = by_chrom.get(canonical_chrom(chrom_raw), [])
        idx = bisect_left(rows, pos, key=lambda row: row[0]) - 1
        if idx >= 0 and pos <= rows[idx][1]:
            matched_lr.append(rows[idx][2])
            matched_baf.append(rows[idx][3])
            matched_vaf.append(vaf)
    if len(matched_vaf) < 10:
        return np.zeros((len(purity_vals), len(ploidy_vals)), dtype=np.float64)

    total = np.zeros((len(purity_vals), len(ploidy_vals)))
    for offset in range(0, len(matched_vaf), 128):
        vafs = matched_vaf[offset : offset + 128]
        total += len(vafs) * vaf_block_loss(
            matched_lr[offset : offset + 128], vafs, purity_vals, ploidy_vals, matched_baf[offset : offset + 128]
        )
    return total / len(matched_vaf)


def vaf_block_loss(
    matched_lr: Sequence[float],
    matched_vaf: Sequence[float],
    purity_vals: np.ndarray,
    ploidy_vals: np.ndarray,
    minor_bafs: Sequence[float | None] | None = None,
) -> np.ndarray:
    r2 = np.power(2.0, np.asarray(matched_lr, dtype=np.float64))[:, None, None]
    vaf_obs = np.asarray(matched_vaf, dtype=np.float64)[:, None, None]
    p = purity_vals[None, :, None]
    q = ploidy_vals[None, None, :]

    denom_mean = 2.0 * (1.0 - p) + p * q
    cn_tot = np.maximum(1.0, np.rint((r2 * denom_mean - 2.0 * (1.0 - p)) / p))
    seg_denom = 2.0 * (1.0 - p) + p * cn_tot
    minor = np.floor(cn_tot / 2)
    if minor_bafs is not None:
        baf = np.asarray(minor_bafs, dtype=float)[:, None, None]
        inferred = np.rint((baf * seg_denom - (1 - p)) / p)
        minor = np.where(np.isnan(baf), minor, np.clip(inferred, 0, minor))
    major = cn_tot - minor
    nearest_mult = np.clip(np.rint(vaf_obs * seg_denom / p), 1, major)
    max_clonal_vaf = p * major / seg_denom
    overshoot = np.maximum(0.0, vaf_obs - max_clonal_vaf - 0.05)
    pred_vaf = (p * nearest_mult) / np.maximum(seg_denom, 1e-6)
    # Score residuals for the clonal multiplicity model.
    sq_err = (vaf_obs - pred_vaf) ** 2 + 6.0 * (overshoot**2)
    return 0.65 * np.mean(sq_err, axis=0)


def _pool_targets(items: list[tuple[DepthBin, float]], window: int) -> list[tuple[DepthBin, float]]:
    """Stabilize noisy, uneven exome target ratios with within-window medians."""
    pooled = []
    for _, targets in itertools.groupby(items, key=lambda pair: pair[0].start // window):
        group = list(targets)
        first, last = group[0][0], group[-1][0]
        bafs = [b.minor_baf for b, _ in group if b.minor_baf is not None]
        b = replace(
            first,
            end=last.end,
            minor_baf=statistics.median(bafs) if bafs else None,
            n_het_snps=sum(b.n_het_snps for b, _ in group),
            h1_depth=None,
            h2_depth=None,
        )
        pooled.append((b, statistics.median(lr for _, lr in group)))
    return pooled


def _segmentation_groups(valid_bins: Sequence[DepthBin], norm_log2r: Sequence[float], genome_build: str):
    """Keep input chromosome order and separate pseudoautosomal boundaries."""
    # Group bins by canonical chromosome, keeping PAR and non-PAR intervals separate on chrX/chrY.
    by_chrom: dict[str, list[tuple[DepthBin, float]]] = {}
    for b, lr in zip(valid_bins, norm_log2r, strict=True):
        by_chrom.setdefault(canonical_chrom(b.chrom), []).append((b, lr))

    # Keep PAR1 and PAR2 separate even when the capture panel omits the intervening sequence.
    regions = GRCH38_PAR_REGIONS if genome_build == "GRCh38" else GRCH37_PAR_REGIONS

    def group_key(item: tuple[DepthBin, float]) -> tuple[str, bool, int]:
        b = item[0]
        cc = canonical_chrom(b.chrom)
        if cc not in regions:
            return cc, False, 0
        par = is_par_interval(cc, b.start, b.end, genome_build=genome_build)
        region = sum(b.start + b.end >= 2 * boundary for pair in regions.get(cc, ()) for boundary in pair)
        return cc, par, region

    for cc, pairs in by_chrom.items():
        pairs.sort(key=lambda item: item[0].start)
        if any(b[0].start < a[0].end for a, b in itertools.pairwise(pairs)):
            raise ValueError(f"Overlapping depth bins on {cc}")
        if cc not in regions:
            # Autosomes already form a single group. Avoid copying and
            # reclassifying every capture target before pooling.
            yield cc, False, pairs
        else:
            for (_, par, _), group in itertools.groupby(pairs, key=group_key):
                yield cc, par, list(group)


def profile_cn(
    bins: Sequence[DepthBin],
    *,
    genome_build: str = "GRCh38",
    somatic_vafs: Sequence[tuple[str, int, float]] | None = None,
    rna_purity_prior: float | None = None,
    rna_purity_weight: float = 0.08,
    sv_breakpoints: Mapping[str, Sequence[int]] | None = None,
    inferred_sex: str | None = None,
    min_purity: float = 0.10,
    max_purity: float = 1.00,
    purity_grid_points: int = 91,
    min_ploidy: float = 1.20,
    max_ploidy: float = 5.20,
    ploidy_grid_points: int = 81,
    assay: str = "wgs",
    preservation: str = "unknown",
    segmentation_penalty: float | None = None,
    wes_window_bp: int = 1_000_000,
    min_segment_bins: int = 2,
    loh_minor_cn_threshold: float = 0.45,
    loh_baf_threshold: float = 0.18,
    backend: str = "auto",
    output_tsv: str | Path | None = None,
) -> CopyNumberResult:
    """Infer genome-wide copy number, purity, ploidy, WGD, and sex karyotype.

    Parameters
    ----------
    bins
        Genomic read-depth and optional germline het-SNP BAF bins.
    genome_build
        Reference genome build (``"GRCh38"`` or ``"GRCh37"``) for PAR1/PAR2 scaling.
    somatic_vafs
        Optional autosomal somatic SNV ``(chrom, pos, vaf)`` tuples used to
        anchor purity/ploidy solutions against clonal multiplicity peaks.
    rna_purity_prior
        Optional RNA-derived purity estimate in ``(0, 1]`` used as a gentle Gaussian prior.
    sv_breakpoints
        Optional mapping ``chrom -> positions`` of somatic SV breakends that lower the
        segmentation barrier at matching bin boundaries.
    backend
        Execution backend (``"auto"``, ``"numpy"``, ``"parakeet"``, or ``"parakeet:<target>"``).
    output_tsv
        Optional output path to write 1-based inclusive Vaxrank-compatible ``cn_segments.tsv``.

    Returns
    -------
    CopyNumberResult
        Joint copy-number, purity, ploidy, WGD, and sex-karyotype inference result.
    """
    if not (
        0 < min_purity <= max_purity <= 1
        and 0 < min_ploidy <= max_ploidy
        and min_segment_bins > 0
        and purity_grid_points >= 1
        and ploidy_grid_points >= 1
    ):
        raise ValueError("Invalid CN grid or minimum segment size")
    if ploidy_grid_points == 1 and min_ploidy != max_ploidy:
        raise ValueError("Use at least two ploidy grid points, or set a fixed ploidy")
    if purity_grid_points == 1 and min_purity != max_purity:
        raise ValueError("Use at least two purity grid points, or set a fixed purity")
    if rna_purity_weight == 0:
        rna_purity_prior = None
    if rna_purity_prior is not None and not 0 < rna_purity_prior <= 1:
        raise ValueError("RNA purity prior must be in (0, 1]")
    if segmentation_penalty is None:
        segmentation_penalty = 0.08 * (1.8 if assay != "wgs" else 1) * (1.5 if preservation == "ffpe" else 1)
    if not all(math.isfinite(x) and x >= 0 for x in (segmentation_penalty, wes_window_bp, rna_purity_weight)):
        raise ValueError("Penalties, window size and prior weight must be nonnegative")
    if not bins:
        raise ValueError("profile_cn requires at least one DepthBin")
    if genome_build not in ("GRCh37", "GRCh38") or assay not in ("wgs", "wes", "panel"):
        raise ValueError("Expected GRCh37/GRCh38 and wgs/wes/panel")
    for b in bins:
        if (
            b.n_het_snps < 0
            or (b.gc_fraction is not None and not 0 <= b.gc_fraction <= 1)
            or (b.h1_depth is not None and not 0 <= b.h1_depth < math.inf)
            or (b.h2_depth is not None and not 0 <= b.h2_depth < math.inf)
            or b.start < 0
            or b.end <= b.start
            or not 0 <= b.normal_depth < math.inf
            or not 0 <= b.tumor_depth < math.inf
            or (b.minor_baf is not None and not 0 <= b.minor_baf <= 0.5)
        ):
            raise ValueError(f"Invalid depth bin: {b}")
    t0 = time.perf_counter()
    backend_used = resolve_array_backend(backend)

    # Exclude zero-normal-depth bins (centromeres / unmappable regions) before normalization.
    valid_bins = [b for b in bins if b.normal_depth > 0.0]
    excluded_zero = len(bins) - len(valid_bins)
    if not valid_bins:
        raise ValueError("All supplied DepthBin records have normal_depth <= 0")

    if not any(b.tumor_depth > 0 for b in valid_bins):
        raise ValueError("No tumor coverage in callable bins")
    sex = inferred_sex or infer_sex_karyotype(bins, genome_build=genome_build)
    pool = (
        assay == "wes"
        and wes_window_bp > 0
        and len(valid_bins) > 1000
        and statistics.median(b.end - b.start for b in valid_bins) < 10000
    )
    if pool and statistics.median(b.normal_depth for b in valid_bins) >= 20:
        valid_bins = [b for b in valid_bins if b.normal_depth >= 10]
    for i, b in enumerate(valid_bins):
        if b.minor_baf is None and b.h1_depth is not None and b.h2_depth is not None:
            total = b.h1_depth + b.h2_depth
            if total:
                valid_bins[i] = replace(b, minor_baf=min(b.h1_depth, b.h2_depth) / total)
    norm_log2r = gc_normalize_log2_ratios(valid_bins)

    sv_by_chrom: dict[str, list[int]] = {}
    sv_hints_used = 0
    if sv_breakpoints:
        for c, positions in sv_breakpoints.items():
            cc = canonical_chrom(c)
            pos_list = sorted(int(p) for p in positions)
            sv_by_chrom[cc] = pos_list
            sv_hints_used += len(pos_list)

    raw_segments: list[tuple[str, int, int, float, float | None, int, bool]] = []
    for cc, par_flag, items in _segmentation_groups(valid_bins, norm_log2r, genome_build):
        if pool:
            items = _pool_targets(items, wes_window_bp)
        grp_bins = [b for b, _ in items]
        grp_lrs = [lr for _, lr in items]
        # Ignore noisy false-het BAF on male hemizygous non-PAR chrX/chrY (#319 fix).
        ignore_baf = sex == "XY" and cc in ("chrX", "chrY") and not par_flag
        spans = segment_chromosome_bins(
            grp_bins,
            grp_lrs,
            ignore_baf=ignore_baf,
            sv_breakpoints=sv_by_chrom.get(cc, ()),
            penalty=segmentation_penalty,
            min_bins=min_segment_bins,
        )
        for lo, hi in spans:
            sub = items[lo:hi]
            seg_lr = statistics.median([lr for _, lr in sub])
            seg_bafs = [] if ignore_baf else [b.minor_baf for b, _ in sub if b.minor_baf is not None]
            seg_baf = statistics.median(seg_bafs) if seg_bafs else None
            if seg_bafs and any(b.n_het_snps > 1 for b, _ in sub):
                # Weight the segment median by observed heterozygote support.
                weights = sorted((b.minor_baf, max(1, b.n_het_snps)) for b, _ in sub if b.minor_baf is not None)
                half = sum(w for _, w in weights) / 2
                for value, weight in weights:
                    half -= weight
                    if half <= 0:
                        seg_baf = value
                        break
            raw_segments.append((cc, sub[0][0].start, sub[-1][0].end, seg_lr, seg_baf, len(sub), par_flag))

    # Fit purity & ploidy strictly on autosomal segments (avoid sex-chrom ploidy distortion).
    fit_segs = [s for s in raw_segments if s[0] in AUTOSOMES]
    seg_lrs = [s[3] for s in fit_segs]
    seg_bafs = [s[4] for s in fit_segs]
    raw_weights = [float(s[5] if assay != "wgs" else max(1, s[2] - s[1])) for s in fit_segs]
    w_sum = max(1e-9, sum(raw_weights))
    norm_w = [w / w_sum for w in raw_weights]

    p_vals = np.linspace(min_purity, max_purity, purity_grid_points, dtype=np.float64)
    q_vals = np.linspace(min_ploidy, max_ploidy, ploidy_grid_points, dtype=np.float64)

    use_parakeet = backend_used.startswith("parakeet:")
    sub_backend = backend_used.split(":", 1)[1] if use_parakeet else ""
    use_f32 = sub_backend == "metal"
    dtype = np.float32 if use_f32 else np.float64

    r2_arr = np.power(2.0, np.asarray(seg_lrs, dtype=dtype)).reshape((-1, 1, 1))
    baf_arr = np.asarray([float(b) if b is not None else 0.5 for b in seg_bafs], dtype=dtype).reshape((-1, 1, 1))
    has_baf_arr = np.asarray([1.0 if b is not None else 0.0 for b in seg_bafs], dtype=dtype).reshape((-1, 1, 1))
    wt_arr = np.asarray(norm_w, dtype=dtype).reshape((-1, 1, 1))
    pg = p_vals.astype(dtype).reshape((1, -1, 1))
    qg = q_vals.astype(dtype).reshape((1, 1, -1))

    # Bound scratch space even for exomes with thousands of segments.
    kernel = compile_cn_kernel(sub_backend, use_f32=use_f32) if use_parakeet else cn_grid_loss_f64
    loss_mat = np.zeros((len(p_vals), len(q_vals)))
    for start in range(0, len(fit_segs), 128):
        part = slice(start, start + 128)
        block = np.asarray(
            kernel(r2_arr[part], baf_arr[part], has_baf_arr[part], wt_arr[part], pg, qg), dtype=np.float64
        )
        loss_mat += block
    loss_mat += 0.015 * (q_vals - 2) ** 2
    broad_signal = any(
        s[5] >= 10 and (abs(s[3]) >= 0.20 or (s[4] is not None and s[4] < 0.33)) for s in fit_segs if s[0] in AUTOSOMES
    )
    depth_only = (
        float(p_vals[int(np.argmin(loss_mat.min(axis=1)))])
        if broad_signal and np.ptp(loss_mat.min(axis=1)) > 1e-6
        else None
    )
    somatic_anchored = False
    if somatic_vafs and len(somatic_vafs) >= 10:
        penalty = somatic_vaf_grid_penalty(fit_segs, somatic_vafs, p_vals, q_vals)
        if np.any(penalty):
            loss_mat += penalty
            somatic_anchored = True

    if rna_purity_prior is not None:
        loss_mat = loss_mat + rna_purity_weight * ((p_vals[:, None] - float(rna_purity_prior)) ** 2)

    # Envelope over near-optimal solutions including distinct ploidy modes.
    profile_loss = loss_mat.min(axis=1)
    tolerance = {"wgs": 0.004, "wes": 0.012, "panel": 0.025}[assay]
    if preservation == "ffpe":
        tolerance *= 1.5
    supported = p_vals[profile_loss <= np.min(profile_loss) + tolerance]
    identifiable = (
        (depth_only is not None or somatic_anchored)
        and np.ptp(supported) < 0.95 * (max_purity - min_purity)
        and assay != "panel"
    )
    best_i, best_j = divmod(int(np.argmin(loss_mat)), len(q_vals))
    if min_purity == max_purity:
        identifiable = True
    if not identifiable and not somatic_anchored and rna_purity_prior is None:
        # Tie-break on a pure-sample scaling for relative CN only. Do not report this as a purity estimate.
        best_i = len(p_vals) - 1
        best_j = int(np.argmin(loss_mat[best_i]))
    purity = round(float(p_vals[best_i]), 4)
    ploidy = round(float(q_vals[best_j]), 4)

    denom_mean = 2.0 * (1.0 - purity) + purity * ploidy
    segments: list[CopyNumberSegment] = []
    auto_bp = 0
    major_ge2_bp = 0

    for cc, start, end, lr, baf, n_bins, par_flag in raw_segments:
        norm_cn = normal_cn_for_interval(cc, start, end, sex, genome_build=genome_build)
        if norm_cn == 0:
            # Female chrY has zero matched-normal copies -> tumor CN = 0.
            cn_cont = 0.0
            cn_int = 0
            major_int = 0
            minor_int = 0
            is_loh = False
        elif norm_cn == 1:
            # Hemizygous male non-PAR chrX/chrY: baseline normal copy number is 1, minor CN is always 0.
            cn_cont = max(0.0, ((2.0**lr) * (denom_mean / 2.0) - (1.0 - purity)) / max(purity, 1e-4))
            cn_int = round(cn_cont)
            major_int = cn_int
            minor_int = 0
            is_loh = False
        else:
            cn_cont = max(0.0, ((2.0**lr) * denom_mean - 2.0 * (1.0 - purity)) / max(purity, 1e-4))
            cn_int = round(cn_cont)
            if baf is not None:
                seg_denom = 2.0 * (1.0 - purity) + purity * cn_cont
                minor_cont = max(0.0, (baf * seg_denom - (1.0 - purity)) / max(purity, 1e-4))
                minor_int = min(cn_int // 2, round(minor_cont))
                major_int = max(0, cn_int - minor_int)
                is_loh = (
                    cn_int >= 1 and minor_int == 0 and (minor_cont < loh_minor_cn_threshold or baf <= loh_baf_threshold)
                )
            else:
                minor_int = cn_int // 2
                major_int = cn_int - minor_int
                is_loh = cn_int == 1

        seg = CopyNumberSegment(
            chrom=cc,
            start=start,
            end=end,
            cn_major=major_int,
            cn_minor=minor_int,
            cn_total=cn_int,
            log2_ratio=round(lr, 4),
            minor_baf=round(baf, 4) if baf is not None else None,
            n_bins=n_bins,
            loh=is_loh,
            is_par=par_flag,
            subclonal_cn=round(cn_cont, 3) if abs(cn_cont - cn_int) >= 0.25 else None,
        )
        segments.append(seg)
        if cc in AUTOSOMES:
            span = end - start
            auto_bp += span
            if major_int >= 2:
                major_ge2_bp += span

    wgd = bool(auto_bp > 0 and (major_ge2_bp / auto_bp) >= 0.50)
    result = CopyNumberResult(
        purity=purity,
        purity_range=(round(float(supported[0]), 4), round(float(supported[-1]), 4))
        if identifiable and purity_grid_points > 1 and max_purity > min_purity
        else None,
        purity_identifiable=bool(identifiable),
        depth_only_purity=round(depth_only, 4) if depth_only is not None and identifiable else None,
        median_cn_scale=ploidy,
        ploidy=round(sum((s.end - s.start) * s.cn_total for s in segments if s.chrom in AUTOSOMES) / auto_bp, 4)
        if auto_bp
        else ploidy,
        wgd=wgd,
        inferred_sex=sex,
        segments=tuple(segments),
        excluded_zero_depth_bins=excluded_zero,
        somatic_vaf_anchored=somatic_anchored,
        rna_purity_prior=rna_purity_prior,
        sv_breakpoint_hints_used=sv_hints_used,
        backend_used=backend_used,
        wall_seconds=round(max(time.perf_counter() - t0, 1e-9), 6),
    )
    if output_tsv is not None:
        write_cn_segments_tsv(result, output_tsv)
    return result


def lookup_segment(
    segments: Sequence[CopyNumberSegment],
    chrom: str,
    start: int,
    end: int,
) -> CopyNumberSegment | None:
    """Return the copy-number segment with maximum overlap against ``[start, end)``."""
    cc = canonical_chrom(chrom)
    best: CopyNumberSegment | None = None
    best_overlap = 0
    for seg in segments:
        if canonical_chrom(seg.chrom) != cc:
            continue
        ov = min(seg.end, end) - max(seg.start, start)
        if ov > best_overlap:
            best_overlap = ov
            best = seg
    return best


def write_cn_segments_tsv(result: CopyNumberResult, path: str | Path) -> Path:
    """Write allele-specific copy-number segments as 1-based inclusive Vaxrank-compatible TSV."""
    out = Path(path)
    out.parent.mkdir(parents=True, exist_ok=True)
    lines = [
        "chrom\tstart\tend\tcn_major\tcn_minor\tcn_total\tlog2_ratio\tminor_baf\tloh\tis_par\tn_bins\tsubclonal_cn"
    ]
    for seg in result.segments:
        baf_str = "" if seg.minor_baf is None else f"{seg.minor_baf:.4f}"
        lines.append(
            f"{seg.chrom}\t{seg.start + 1}\t{seg.end}\t{seg.cn_major}\t{seg.cn_minor}\t"
            f"{seg.cn_total}\t{seg.log2_ratio:.4f}\t{baf_str}\t{str(seg.loh).lower()}\t{str(seg.is_par).lower()}"
            f"\t{seg.n_bins}\t{seg.subclonal_cn if seg.subclonal_cn is not None else ''}"
        )
    out.write_text("\n".join(lines) + "\n", encoding="utf-8")
    return out
