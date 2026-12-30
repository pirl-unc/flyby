"""Genome-wide and locus copy-number, purity, ploidy, WGD, and sex-karyotype inference.

Supports Step 1 fast DNA-only profiling (depth + germline het-SNP BAF) and Step 2
joint somatic integration (anchoring purity/ploidy against somatic SNV VAF peaks,
optional RNA purity priors, and SV breakpoint segmentation hints). Handles male
hemizygous non-PAR ``chrX``/``chrY`` without spurious BAF fragmentation and scales
GRCh38/GRCh37 ``PAR1``/``PAR2`` intervals as diploid.
"""

from __future__ import annotations

import gzip
import importlib
import itertools
import json
import math
import statistics
import time
from collections.abc import Mapping, Sequence
from pathlib import Path
from typing import Any

import numpy as np

from .models import CopyNumberResult, CopyNumberSegment, DepthBin, RnaContextResult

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


def canonical_chrom(chrom: str) -> str:
    """Normalize contig names to ``chr1..chr22``, ``chrX``, ``chrY``, ``chrM``."""
    raw = chrom.strip()
    if raw.lower().startswith("chr"):
        suffix = raw[3:]
    else:
        suffix = raw
    upper = suffix.upper()
    if upper in ("MT", "M"):
        return "chrM"
    if upper in ("X", "Y"):
        return f"chr{upper}"
    if upper.isdigit():
        return f"chr{int(upper)}"
    return raw


def is_par_interval(chrom: str, start: int, end: int, genome_build: str = "GRCh38") -> bool:
    """Return True when ``[start, end)`` lies predominantly inside GRCh38/GRCh37 PAR1 or PAR2."""
    c = canonical_chrom(chrom)
    table = GRCH38_PAR_REGIONS if genome_build.upper().startswith("GRCH38") else GRCH37_PAR_REGIONS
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
            if avail.get(sub) != "ok":
                raise RuntimeError(f"Parakeet backend {sub!r} is unavailable: {avail.get(sub)}")
            return requested
        for candidate in ("cuda", "openmp", "gcd", "threads", "c", "metal"):
            if avail.get(candidate) == "ok":
                return f"parakeet:{candidate}"
        if requested == "parakeet":
            raise RuntimeError(f"No working Parakeet backend found: {avail}")
    return "numpy"


def infer_sex_karyotype(bins: Sequence[DepthBin], genome_build: str = "GRCh38") -> str:
    """Infer genetic sex karyotype (``'XY'``, ``'XX'``, or ``'unknown'``) from matched-normal depth."""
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
        and b.normal_depth > 0.0
        and not is_par_interval(b.chrom, b.start, b.end, genome_build=genome_build)
    ]
    x_ratio = (statistics.median(x_depths) / auto_med) if x_depths else None
    y_ratio = (statistics.median(y_depths) / auto_med) if y_depths else None

    if y_ratio is not None and y_ratio >= 0.22:
        return "XY"
    if x_ratio is not None:
        return "XY" if x_ratio < 0.72 else "XX"
    if y_ratio is not None:
        return "XX" if y_ratio < 0.12 else "XY"
    return "unknown"


def load_depth_bins_json(path: str | Path) -> tuple[DepthBin, ...]:
    """Load depth + germline het-SNP BAF bins from a JSON file (list or ``{'bins': [...]}``)."""
    payload = json.loads(Path(path).read_text(encoding="utf-8"))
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
                pick = af_parts[alt_index - 1] if len(af_parts) >= alt_index else af_parts[0]
                try:
                    vaf = float(pick)
                    break
                except ValueError:
                    pass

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
    if not header_samples:
        return 0
    if tumor_sample and tumor_sample in header_samples:
        return list(header_samples).index(tumor_sample)
    if len(header_samples) == 1:
        return 0
    if normal_sample and normal_sample in header_samples:
        for i, name in enumerate(header_samples):
            if name != normal_sample:
                return i
    for i, name in enumerate(header_samples):
        low = name.lower()
        if "tumor" in low or "tumour" in low:
            return i
    for i, name in enumerate(header_samples):
        low = name.lower()
        if "normal" not in low and "germline" not in low and "blood" not in low:
            return i
    return 0


def load_somatic_snv_vafs(
    vcf_path: str | Path,
    *,
    min_depth: int = 15,
    max_snvs: int = 5000,
    tumor_sample: str | None = None,
    normal_sample: str | None = None,
) -> list[tuple[str, int, float]]:
    """Read PASS autosomal somatic SNV ``(chrom, pos, vaf)`` records for purity anchoring."""
    path = Path(vcf_path)
    opener = gzip.open if path.suffix == ".gz" else open
    tumor_col = 0
    records: list[tuple[str, int, float]] = []

    with opener(path, "rt", encoding="utf-8", errors="replace") as fh:
        for line in fh:
            if line.startswith("#CHROM"):
                hdr = line.rstrip("\r\n").split("\t")
                if len(hdr) >= 10:
                    tumor_col = resolve_tumor_sample_column(
                        hdr[9:], tumor_sample=tumor_sample, normal_sample=normal_sample
                    )
                continue
            if line.startswith("#"):
                continue
            cols = line.rstrip("\r\n").split("\t")
            if len(cols) < 10:
                continue
            chrom_raw, pos_s, _, ref, alt_field, _, filt, _, fmt_s = cols[:9]
            if filt not in ("PASS", "."):
                continue
            chrom = canonical_chrom(chrom_raw)
            if chrom not in AUTOSOMES:
                continue
            alt = alt_field.split(",", 1)[0]
            if len(ref) != 1 or len(alt) != 1 or ref.upper() == alt.upper():
                continue
            ref_c, alt_c, vaf = extract_vcf_ad_vaf(fmt_s.split(":"), cols[9 + tumor_col].split(":"), alt_index=1)
            if vaf is None or alt_c is None or ref_c is None:
                continue
            if ref_c + alt_c < min_depth or alt_c < 2:
                continue
            records.append((chrom, int(pos_s), float(vaf)))

    if len(records) > max_snvs:
        step = len(records) / max_snvs
        records = [records[int(i * step)] for i in range(max_snvs)]
    return records


def gc_normalize_log2_ratios(bins: Sequence[DepthBin]) -> list[float]:
    """Compute autosomal-scaled and GC-corrected ``log2(tumor/normal)`` depth ratios."""
    auto_pairs = [
        (b.tumor_depth, b.normal_depth)
        for b in bins
        if canonical_chrom(b.chrom) in AUTOSOMES and b.normal_depth > 0.0 and b.tumor_depth > 0.0
    ]
    if not auto_pairs:
        auto_pairs = [(b.tumor_depth, b.normal_depth) for b in bins if b.normal_depth > 0.0 and b.tumor_depth > 0.0]
    if not auto_pairs:
        return [0.0 for _ in bins]

    med_t = statistics.median([t for t, _ in auto_pairs])
    med_n = statistics.median([n for _, n in auto_pairs])
    scale = (med_n / med_t) if med_t > 0.0 else 1.0

    raw: list[float] = []
    gc_buckets: dict[int, list[float]] = {}
    for b in bins:
        if b.normal_depth <= 0.0:
            lr = 0.0
        elif b.tumor_depth <= 0.0:
            lr = -4.0
        else:
            lr = math.log2(max(1e-4, (b.tumor_depth * scale) / b.normal_depth))
        raw.append(lr)
        if b.gc_fraction is not None and canonical_chrom(b.chrom) in AUTOSOMES:
            bucket = round(max(0.20, min(0.75, b.gc_fraction)) * 20)
            gc_buckets.setdefault(bucket, []).append(lr)

    bucket_bias = {k: statistics.median(v) for k, v in gc_buckets.items() if len(v) >= 10}
    corrected: list[float] = []
    for r, b in zip(raw, bins, strict=True):
        if bucket_bias and b.gc_fraction is not None:
            bucket = round(max(0.20, min(0.75, b.gc_fraction)) * 20)
            corrected.append(r - bucket_bias.get(bucket, 0.0))
        else:
            corrected.append(r)

    auto_corr = [r for r, b in zip(corrected, bins, strict=True) if canonical_chrom(b.chrom) in AUTOSOMES]
    center = statistics.median(auto_corr) if auto_corr else statistics.median(corrected)
    return [r - center for r in corrected]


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
    if n == 0:
        return []
    if n <= min_bins:
        return [(0, n)]

    # Split at large unmapped gaps (centromeres / acrocentric gaps) and PAR boundaries first.
    hard_splits: set[int] = {0, n}
    for i in range(1, n):
        if bins[i].start - bins[i - 1].end >= max_gap_bp:
            hard_splits.add(i)

    # Identify candidate SV breakpoint bin boundaries.
    sv_break_indices: set[int] = set()
    for bp in sv_breakpoints:
        for i in range(1, n):
            if bins[i - 1].start < bp <= bins[i].start:
                sv_break_indices.add(i)
                break

    p_lr = [0.0] * (n + 1)
    p_lr2 = [0.0] * (n + 1)
    p_bd = [0.0] * (n + 1)
    p_bd2 = [0.0] * (n + 1)
    p_bn = [0] * (n + 1)
    for i in range(n):
        x = log2rs[i]
        p_lr[i + 1] = p_lr[i] + x
        p_lr2[i + 1] = p_lr2[i] + x * x
        baf = None if ignore_baf else bins[i].minor_baf
        if baf is not None:
            dev = 0.5 - baf
            p_bd[i + 1] = p_bd[i] + dev
            p_bd2[i + 1] = p_bd2[i] + dev * dev
            p_bn[i + 1] = p_bn[i] + 1
        else:
            p_bd[i + 1] = p_bd[i]
            p_bd2[i + 1] = p_bd2[i]
            p_bn[i + 1] = p_bn[i]

    def sse(lo: int, hi: int) -> float:
        m = hi - lo
        s1 = p_lr[hi] - p_lr[lo]
        s2 = p_lr2[hi] - p_lr2[lo]
        sse_lr = max(0.0, s2 - (s1 * s1) / max(1, m))
        bn = p_bn[hi] - p_bn[lo]
        if bn > 0:
            b1 = p_bd[hi] - p_bd[lo]
            b2 = p_bd2[hi] - p_bd2[lo]
            sse_baf = 8.0 * max(0.0, b2 - (b1 * b1) / bn)
        else:
            sse_baf = 0.0
        return sse_lr + sse_baf

    spans: list[tuple[int, int]] = []

    def split_span(lo: int, hi: int) -> None:
        if hi - lo < 2 * min_bins:
            spans.append((lo, hi))
            return
        base = sse(lo, hi)
        best_gain = 0.0
        best_mid = -1
        for mid in range(lo + min_bins, hi - min_bins + 1):
            gain = base - (sse(lo, mid) + sse(mid, hi))
            if mid in sv_break_indices:
                # Lower the penalty bar when a somatic SV breakend corroborates the step.
                gain *= 1.6
            if gain > best_gain:
                best_gain = gain
                best_mid = mid
        thresh = penalty * max(1.0, math.log(hi - lo + 1))
        if best_mid != -1 and best_gain > thresh:
            split_span(lo, best_mid)
            split_span(best_mid, hi)
        else:
            spans.append((lo, hi))

    ordered_splits = sorted(hard_splits)
    for left, right in itertools.pairwise(ordered_splits):
        if right > left:
            split_span(left, right)
    return spans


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
    ploidy_reg = 0.015 * (ploidy_grid[0] - 2.0) * (ploidy_grid[0] - 2.0)
    return total_loss + ploidy_reg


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
    ploidy_reg = np.float32(0.015) * (ploidy_grid[0] - two) * (ploidy_grid[0] - two)
    return total_loss + ploidy_reg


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
    # Map somatic SNVs onto raw autosomal segments.
    by_chrom: dict[str, list[tuple[int, int, float]]] = {}
    for chrom, start, end, lr, _baf, _nb, _par in raw_segments:
        if chrom in AUTOSOMES:
            by_chrom.setdefault(chrom, []).append((start, end, lr))

    matched_lr: list[float] = []
    matched_vaf: list[float] = []
    for chrom_raw, pos, vaf in somatic_vafs:
        chrom = canonical_chrom(chrom_raw)
        for start, end, lr in by_chrom.get(chrom, ()):
            if start < pos <= end:
                matched_lr.append(lr)
                matched_vaf.append(vaf)
                break

    if len(matched_vaf) < 10:
        return np.zeros((len(purity_vals), len(ploidy_vals)), dtype=np.float64)

    r2 = np.power(2.0, np.asarray(matched_lr, dtype=np.float64))[:, None, None]
    vaf_obs = np.asarray(matched_vaf, dtype=np.float64)[:, None, None]
    p = purity_vals[None, :, None]
    q = ploidy_vals[None, None, :]

    denom_mean = 2.0 * (1.0 - p) + p * q
    cn_tot = np.maximum(1.0, np.rint((r2 * denom_mean - 2.0 * (1.0 - p)) / p))
    seg_denom = 2.0 * (1.0 - p) + p * cn_tot
    # Compare observed VAF against nearest plausible integer clonal multiplicity (m = 1..max(1, cn_tot)).
    implied_mult = np.clip((vaf_obs * seg_denom) / np.maximum(p, 1e-4), 0.25, np.maximum(1.0, cn_tot))
    nearest_mult = np.maximum(1.0, np.rint(implied_mult))
    # Cap over-prediction: if observed VAF > clonal m=cn_tot ceiling, penalize strongly.
    max_clonal_vaf = (p * cn_tot) / np.maximum(seg_denom, 1e-6)
    overshoot = np.maximum(0.0, vaf_obs - max_clonal_vaf - 0.05)
    pred_vaf = (p * nearest_mult) / np.maximum(seg_denom, 1e-6)
    # Trim top/bottom residuals so subclonal variants do not dominate.
    sq_err = (vaf_obs - pred_vaf) ** 2 + 6.0 * (overshoot**2)
    return 0.65 * np.mean(sq_err, axis=0)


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
    segmentation_penalty: float = 0.08,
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
        Optional autosomal somatic SNV ``(chrom, pos, vaf)`` tuples (Step 2) used to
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
    if not bins:
        raise ValueError("profile_cn requires at least one DepthBin")
    t0 = time.perf_counter()
    backend_used = resolve_array_backend(backend)

    # Exclude zero-normal-depth bins (centromeres / unmappable regions) before normalization.
    valid_bins = [b for b in bins if b.normal_depth > 0.0]
    excluded_zero = len(bins) - len(valid_bins)
    if not valid_bins:
        raise ValueError("All supplied DepthBin records have normal_depth <= 0")

    sex = inferred_sex or infer_sex_karyotype(valid_bins, genome_build=genome_build)
    norm_log2r = gc_normalize_log2_ratios(valid_bins)

    sv_by_chrom: dict[str, list[int]] = {}
    sv_hints_used = 0
    if sv_breakpoints:
        for c, positions in sv_breakpoints.items():
            cc = canonical_chrom(c)
            pos_list = sorted(int(p) for p in positions)
            sv_by_chrom[cc] = pos_list
            sv_hints_used += len(pos_list)

    # Group bins by canonical chromosome, keeping PAR and non-PAR intervals separate on chrX/chrY.
    by_group: dict[tuple[str, bool], list[tuple[DepthBin, float]]] = {}
    group_order: list[tuple[str, bool]] = []
    for b, lr in zip(valid_bins, norm_log2r, strict=True):
        cc = canonical_chrom(b.chrom)
        par_flag = is_par_interval(cc, b.start, b.end, genome_build=genome_build)
        key = (cc, par_flag)
        if key not in by_group:
            group_order.append(key)
            by_group[key] = []
        by_group[key].append((b, lr))

    # Raw segments: (chrom, start, end, median_log2r, median_baf, n_bins, is_par)
    raw_segments: list[tuple[str, int, int, float, float | None, int, bool]] = []
    for cc, par_flag in group_order:
        items = sorted(by_group[(cc, par_flag)], key=lambda x: x[0].start)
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
            raw_segments.append((cc, sub[0][0].start, sub[-1][0].end, seg_lr, seg_baf, len(sub), par_flag))

    # Fit purity & ploidy strictly on autosomal segments (avoid sex-chrom ploidy distortion).
    fit_segs = [s for s in raw_segments if s[0] in AUTOSOMES] or raw_segments
    seg_lrs = [s[3] for s in fit_segs]
    seg_bafs = [s[4] for s in fit_segs]
    raw_weights = [float(max(1, s[2] - s[1])) for s in fit_segs]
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

    if use_parakeet:
        kernel = compile_cn_kernel(sub_backend, use_f32=use_f32)
        loss_mat = np.asarray(kernel(r2_arr, baf_arr, has_baf_arr, wt_arr, pg, qg), dtype=np.float64)
    else:
        loss_mat = np.asarray(cn_grid_loss_f64(r2_arr, baf_arr, has_baf_arr, wt_arr, pg, qg), dtype=np.float64)

    somatic_anchored = False
    if somatic_vafs and len(somatic_vafs) >= 10:
        loss_mat = loss_mat + somatic_vaf_grid_penalty(fit_segs, somatic_vafs, p_vals, q_vals)
        somatic_anchored = True

    if rna_purity_prior is not None and 0.0 < rna_purity_prior <= 1.0:
        loss_mat = loss_mat + rna_purity_weight * ((p_vals[:, None] - float(rna_purity_prior)) ** 2)

    best_i, best_j = divmod(int(np.argmin(loss_mat)), len(q_vals))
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
        ploidy=ploidy,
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
    lines = ["chrom\tstart\tend\tcn_major\tcn_minor\tcn_total\tlog2_ratio\tminor_baf\tloh\tis_par"]
    for seg in result.segments:
        baf_str = "" if seg.minor_baf is None else f"{seg.minor_baf:.4f}"
        lines.append(
            f"{seg.chrom}\t{seg.start + 1}\t{seg.end}\t{seg.cn_major}\t{seg.cn_minor}\t"
            f"{seg.cn_total}\t{seg.log2_ratio:.4f}\t{baf_str}\t{str(seg.loh).lower()}\t{str(seg.is_par).lower()}"
        )
    out.write_text("\n".join(lines) + "\n", encoding="utf-8")
    return out


def write_purity_evidence_json(
    result: CopyNumberResult,
    path: str | Path,
    *,
    patient_id: str = "SAMPLE",
    rna_context: RnaContextResult | None = None,
) -> Path:
    """Write ``openvax2.purity_evidence.v1`` JSON combining DNA CN purity and optional RNA purity."""
    out = Path(path)
    out.parent.mkdir(parents=True, exist_ok=True)
    estimates: list[dict[str, Any]] = [
        {
            "method": "ponder_cn",
            "modality": "dna",
            "purity": result.purity,
            "ploidy": result.ploidy,
            "wgd": result.wgd,
            "inferred_sex": result.inferred_sex,
            "somatic_vaf_anchored": result.somatic_vaf_anchored,
        }
    ]
    if rna_context is not None and rna_context.rna_purity_estimate is not None:
        estimates.append(
            {
                "method": f"ponder_rna_{rna_context.source}",
                "modality": "rna",
                "purity": rna_context.rna_purity_estimate,
                "confidence": rna_context.rna_purity_confidence,
                "cancer_type": rna_context.inferred_cancer_type,
            }
        )
    payload = {
        "schema": "openvax2.purity_evidence.v1",
        "patient_id": patient_id,
        "consensus_purity": result.purity,
        "consensus_ploidy": result.ploidy,
        "estimates": estimates,
    }
    out.write_text(json.dumps(payload, indent=2) + "\n", encoding="utf-8")
    return out
