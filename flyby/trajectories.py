"""Recount the union of declared tumor SNVs without merging biological samples."""

from __future__ import annotations

from collections import defaultdict
from dataclasses import dataclass, replace
from itertools import combinations, product
from pathlib import Path
from statistics import NormalDist

import numpy as np

from .cn import AUTOSOMES
from .common import MAX_NORMAL_VAF
from .fingerprint import check_panel_build
from .libraries import RNA_ASSAYS
from .models import Variant
from .quality import normal_signal
from .reads import _germline_records, pileup_counts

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


def _tumor(counts, markers, purity):
    n, k = np.array([counts.get(m, (0, 0)) for m in markers], dtype=np.float64).T
    depth = np.maximum(n, 1)
    f = k / depth
    # Lower end of the Wilson 95% interval. This conservative sensitivity
    # check should not depend on a noisy point estimate from the positive run.
    lower = (k + _Z**2 / 2 - _Z * np.sqrt(k * (1 - f) + _Z**2 / 4)) / (depth + _Z**2)
    upper = -np.expm1(np.log(0.05) / depth)
    return _Tumor((n >= _MIN_DEPTH) & (k >= _MIN_ALT), (n > 0) & (k == 0) & (upper <= 0.05), lower, upper, purity)


def _limited(source, target, autosomal):
    """A zero must still be informative after dilution in the target DNA.

    Assume one mutant copy in a diploid segment and unchanged tumor cell
    fraction carrying the mutation. Unknown source purity defaults to 1,
    giving the smallest projection. Retain the original rule if no target
    purity was supplied. Never upgrade a low-depth result.
    """
    if target.purity is None:
        return np.zeros_like(autosomal)
    baseline = source.purity or 1.0
    projected = target.purity * (np.clip(source.lower, 0, baseline / 2) / baseline)
    return ~autosomal | (target.upper_zero > projected)


def _comparisons(rows, sites, tumors, runs, counts):
    if len(tumors) < 2:
        return
    markers = [row["marker"] for row in rows]
    eligible = np.array([row["normal"] == "low_normal_support" for row in rows])
    autosomal = np.array([site.chrom in AUTOSOMES for site in sites])
    profiles = {k: _tumor(counts[k], markers, runs[k].get("purity")) for k in tumors}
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
        if a.purity is not None or b.purity is not None:
            pair["purity_limited_markers"] = [markers[i] for i in np.flatnonzero(limited)]
        yield pair


def track_markers(report, runs, root: Path, reference) -> dict:
    """Keep all observations separate, including RNA and technical repeats."""
    if report["review_required"]:
        return dict(status="blocked_identity", markers=[])
    sources = _markers(runs, root)
    if not sources:
        return dict(status="no_markers", markers=[])
    sites = sorted(sources, key=lambda s: (s.chrom, s.pos, s.ref, s.alt))
    roles = {s["id"]: s["role"] for s in report["specimens"]}
    counts = {}
    normals, tumors = [], []
    for key, run in runs.items():
        ref = root / run["reference_filename"] if "reference_filename" in run else reference
        counts[key] = pileup_counts(
            root / run["path"], sites, reference_filename=ref, biallelic_only=True, pseudobulk=run["assay"] == "scRNA"
        ).get("bulk", {})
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
    comparisons = list(_comparisons(rows, sites, tumors, runs, counts))
    return dict(status="observed", markers=rows, tumor_dna_pairs=comparisons, normal_checks=checks)
