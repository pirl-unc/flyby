"""Recount the union of declared tumor SNVs without merging biological samples."""

from __future__ import annotations

from collections import Counter, defaultdict
from dataclasses import replace
from itertools import combinations, product
from pathlib import Path

from .common import MAX_NORMAL_VAF
from .fingerprint import check_panel_build
from .libraries import RNA_ASSAYS
from .models import Variant
from .quality import normal_signal
from .reads import _germline_records, pileup_counts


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
        state = "supported" if alt >= 3 and depth >= 15 else "trace"
    else:
        state = "zero_below_5pct" if 0.95**depth <= 0.05 else "low_power"
    return dict(depth=depth, alt=alt, fraction=alt / depth if depth else None, state=state)


def _normal_state(observations, normals):
    measured = [observations[k] for k in normals if observations[k]["depth"] >= 15]
    if any(x["fraction"] >= MAX_NORMAL_VAF for x in measured):
        return "strong_normal_support"
    if any(observations[k]["alt"] >= 2 for k in normals):
        return "normal_trace"
    return "low_normal_support" if measured else "unassessed"


def _compare(rows, left, right):
    """Count differences only at markers with low support in measured normal DNA."""
    counts = Counter()
    for row in rows:
        if row["normal"] != "low_normal_support":
            counts["excluded_normal"] += 1
            continue
        x, y = (row["runs"][k]["state"] for k in (left, right))
        if x == y == "supported":
            counts["shared"] += 1
        elif (x, y) == ("supported", "zero_below_5pct"):
            counts["left_only"] += 1
        elif (y, x) == ("supported", "zero_below_5pct"):
            counts["right_only"] += 1
        elif "supported" in (x, y):
            counts["inconclusive_other"] += 1
        else:
            counts["neither_supported"] += 1
    fields = ("shared", "left_only", "right_only", "inconclusive_other", "neither_supported", "excluded_normal")
    return dict(left=left, right=right, **{name: counts[name] for name in fields})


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
    comparisons = [
        _compare(rows, a, b) for a, b in combinations(tumors, 2) if runs[a]["specimen"] != runs[b]["specimen"]
    ]
    return dict(status="observed", markers=rows, tumor_dna_pairs=comparisons, normal_checks=checks)
