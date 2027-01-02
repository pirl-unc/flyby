"""Recount the union of declared tumor SNVs without merging biological samples."""

from __future__ import annotations

from collections import defaultdict
from dataclasses import dataclass, replace
from itertools import combinations, product
from pathlib import Path
from statistics import NormalDist

import numpy as np

from . import library_cache
from .cn import AUTOSOMES
from .common import MAX_NORMAL_VAF
from .fingerprint import check_panel_build
from .libraries import RNA_ASSAYS
from .models import Variant
from .quality import normal_signal
from .reads import _germline_records, pileup_counts
from .visits import context

_Z = NormalDist().inv_cdf(0.975)
_MIN_ALT = 3
_MIN_DEPTH = 15


def _markers(runs: dict, root: Path) -> dict[Variant, list[str]]:
    markers = defaultdict(list)
    positions = {}
    for key, run in runs.items():
        if "somatic_vcf" not in run:
            continue
        path = root / run["somatic_vcf"]
        check_panel_build(path, run["build"])
        for chrom, pos, ref, alt, _ in _germline_records(path):
            if positions.setdefault((chrom, pos), ref) != ref:
                raise ValueError(f"Disagreeing marker reference bases at {chrom}:{pos}")
            site = Variant(chrom, pos, ref, alt)
            if key not in markers[site]:
                markers[site].append(key)
    return dict(markers)


def _observation(depth: int, alt: int) -> dict:
    # With zero successes the exact one-sided 95% upper limit is
    # 1 - 0.05**(1/n). Retain weak positive observations separately.
    if not depth:
        state = "uncovered"
    elif alt:
        state = "supported" if alt >= _MIN_ALT and depth >= _MIN_DEPTH else "trace"
    else:
        state = "zero_below_5pct" if 0.95**depth <= 0.05 else "low_power"
    return dict(depth=depth, alt=alt, fraction=alt / depth if depth else None, state=state)


def _normal_state(observations, normals):
    measured = [observations[k] for k in normals if observations[k]["depth"] >= _MIN_DEPTH]
    if any(x["fraction"] >= MAX_NORMAL_VAF for x in measured):
        return "strong_normal_support"
    if any(observations[k]["alt"] >= 2 for k in normals):
        return "normal_trace"
    return "low_normal_support" if measured else "unassessed"


@dataclass(frozen=True)
class _Tumor:
    """Masks and sampling bounds for one run, reused across specimen pairs."""

    supported: np.ndarray
    zero: np.ndarray
    lower: np.ndarray
    upper_zero: np.ndarray
    purity: float | None
    single_copy: np.ndarray
    max_copies: np.ndarray
    known: np.ndarray
    segmented: bool


def _tumor(counts, markers, purity, segments, sites, rows, key):
    n, k = np.array([counts.get(m, (0, 0)) for m in markers], dtype=np.float64).T
    depth = np.maximum(n, 1)
    f = k / depth
    # Lower end of the Wilson 95% interval. This conservative sensitivity
    # check should not depend on a noisy point estimate from the positive run.
    lower = (k + _Z**2 / 2 - _Z * np.sqrt(k * (1 - f) + _Z**2 / 4)) / (depth + _Z**2)
    upper = -np.expm1(np.log(0.05) / depth)
    supported = (n >= _MIN_DEPTH) & (k >= _MIN_ALT)
    zero = (n > 0) & (k == 0) & (upper <= 0.05)
    copies = np.ones_like(n)
    known = np.ones(len(n), dtype=bool)
    single_copy = np.full_like(n, (purity or 1.0) / 2)
    if segments is not None:
        known.fill(False)
        for i, site in enumerate(sites):
            segment = segments.find(site)
            obs = rows[i]["runs"][key]
            if segment is None:
                obs["copy_number"] = None
                continue
            major, minor = segment.cn_major, segment.cn_minor
            obs["copy_number"] = dict(major=major, minor=minor, subclonal=segment.subclonal_cn is not None)
            if site.chrom not in AUTOSOMES or not major or segment.subclonal_cn is not None:
                continue
            known[i] = True
            copies[i] = major
            p = purity or 1.0
            single_copy[i] = p / (2 * (1 - p) + p * segment.cn_total)
            if purity and supported[i] and rows[i]["normal"] == "low_normal_support":
                # Multiplicity sensitivity bounds, not a sampling confidence interval.
                ccf = f[i] / single_copy[i]
                obs["ccf_by_multiplicity"] = [float(ccf / major), float(ccf)]
    return _Tumor(supported, zero, lower, upper, purity, single_copy, copies, known, segments is not None)


def _limited(source, target, autosomal):
    """A zero must still be informative after dilution in the target DNA.

    Project the lowest plausible positive clone fraction (up to major
    copy multiplicity) onto one copy in the target. Unmeasured segments,
    subclonal CN and complete deletions cannot resolve mutation loss.
    """
    if target.purity is None:
        return np.full_like(autosomal, source.segmented or target.segmented)
    minimum = np.clip(source.lower / (source.single_copy * source.max_copies), 0, 1)
    projected = target.single_copy * minimum
    return ~autosomal | ~source.known | ~target.known | (target.upper_zero > projected)


def _comparisons(rows, sites, tumors, runs, counts, cn=None):
    if len(tumors) < 2 and not cn:
        return
    markers = [row["marker"] for row in rows]
    eligible = np.array([row["normal"] == "low_normal_support" for row in rows])
    autosomal = np.array([site.chrom in AUTOSOMES for site in sites])
    profiles = {k: _tumor(counts[k], markers, runs[k].get("purity"), (cn or {}).get(k), sites, rows, k) for k in tumors}
    for left, right in combinations(tumors, 2):
        if runs[left]["specimen"] == runs[right]["specimen"]:
            continue
        a, b = profiles[left], profiles[right]
        shared = a.supported & b.supported
        only_a, only_b = a.supported & b.zero, b.supported & a.zero
        limited = eligible & ((only_a & _limited(a, b, autosomal)) | (only_b & _limited(b, a, autosomal)))
        either = a.supported | b.supported
        unclear = (either & ~(shared | only_a | only_b)) | limited
        pair: dict = dict(
            left=left,
            right=right,
            shared=int((eligible & shared).sum()),
            left_only=int((eligible & only_a & ~limited).sum()),
            right_only=int((eligible & only_b & ~limited).sum()),
            inconclusive_other=int((eligible & unclear).sum()),
            neither_supported=int((eligible & ~either).sum()),
            excluded_normal=int((~eligible).sum()),
        )
        if a.purity is not None or b.purity is not None or a.segmented or b.segmented:
            pair["purity_limited_markers"] = [markers[i] for i in np.flatnonzero(limited)]
        yield pair


def track_markers(report, runs, root: Path, reference, directory=None) -> dict:
    """Keep all observations separate, including RNA and technical repeats."""
    if report["review_required"]:
        return dict(status="blocked_identity", markers=[])
    cn, extra = context(report, runs, root)
    sources = _markers(runs, root)
    if not sources:
        return dict(status="no_markers", markers=[], **extra)
    sites = sorted(sources, key=lambda s: (s.chrom, s.pos, s.ref, s.alt))
    roles = {s["id"]: s["role"] for s in report["specimens"]}
    counts = {}
    normals, tumors = [], []
    for key, run in runs.items():
        ref = root / run["reference_filename"] if "reference_filename" in run else reference
        path = root / run["path"]
        entry = library_cache.entry(directory, path, ref, run["assay"], run["build"], "markers")
        known = library_cache.load(entry) or {}
        missing = [s for s in sites if s.mutation_id not in known]
        if missing:
            fresh = pileup_counts(
                path, missing, reference_filename=ref, biallelic_only=True, pseudobulk=run["assay"] == "scRNA"
            ).get("bulk", {})
            known.update({s.mutation_id: fresh.get(s.mutation_id, (0, 0)) for s in missing})
            library_cache.save(entry, known)
        counts[key] = known
        if run["assay"] not in RNA_ASSAYS:
            (normals if roles[run["specimen"]] == "normal" else tumors).append(key)

    rows = []
    for site in sites:
        marker = site.mutation_id
        obs = {k: _observation(*v.get(marker, (0, 0))) for k, v in counts.items()}
        rows.append(dict(marker=marker, sources=sources[site], normal=_normal_state(obs, normals), runs=obs))

    checks = []
    for tumor, normal in product(tumors, normals):
        paired = []
        for site in sites:
            depth, alt = counts[tumor].get(site.mutation_id, (0, 0))
            n, k = counts[normal].get(site.mutation_id, (0, 0))
            paired.append(replace(site, depth=depth, alt_count=alt, normal_depth=n, normal_alt=k))
        stats, warnings, _ = normal_signal(paired)
        checks.append(dict(tumor=tumor, normal=normal, **stats, warnings=warnings))
    comparisons = list(_comparisons(rows, sites, tumors, runs, counts, cn))
    return dict(status="observed", markers=rows, tumor_dna_pairs=comparisons, normal_checks=checks, **extra)
