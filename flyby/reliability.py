"""Empirical exact-pair calibration for matched shared HLA assays."""

from __future__ import annotations

import json
from math import sqrt
from statistics import NormalDist

from .hla import normalize_allele
from .hla_shared import MODEL

_SCHEMA = "flyby-joint-calibration-v1"


def _strata(report):
    """Only comparable, reported diploid pairs can borrow observed exactness."""
    joint = report["joint_hla"]
    if joint.get("model") != MODEL or joint["status"] != "provisional":
        raise ValueError("Calibration requires shared HLA results from the current model")
    roles = {s["id"]: s["role"] for s in report["specimens"]}
    runs = {r["id"]: r for r in report["runs"]}
    assays = []
    for key in joint["representatives"]:
        rank = joint["independent"][key]
        method = rank["method"]
        run = runs[key]
        assays.append(
            (
                roles[run["specimen"]],
                rank["assay"],
                rank["platform"],
                run.get("capture", ""),
                method["build"],
                method["model"],
                method["sha256"],
                method["rescue"],
                "realignment" in rank["loci"]["HLA-B"],
            )
        )
    for gene, locus in joint["loci"].items():
        if len(locus["calls"]) != 2 or locus["status"] not in ("supported", "refined"):
            continue
        review = gene in joint["review_loci"]
        separated = locus["alternatives"][0]["model_weight"] >= 0.95
        key = json.dumps([gene, review, separated, sorted(assays)], separators=(",", ":"))
        yield key, gene, locus


def fit_joint_calibration(cases):
    """Count exact two-field pairs in (patient report, independently typed labels) records."""
    bins = {}
    donors = set()
    for report, labels in cases:
        donor = report["patient_id"]
        if not donor or donor in donors:
            raise ValueError("Use one calibration report per donor")
        donors.add(donor)
        for key, gene, row in _strata(report):
            expected = labels.get(gene)
            if not expected:
                continue
            if (
                isinstance(expected, str)
                or not 1 <= len(expected) <= 2
                or not all(isinstance(a, str) and normalize_allele(a) == (a, gene) for a in expected)
            ):
                raise ValueError(f"Expected independent two-field {gene} labels")
            counts = bins.setdefault(key, dict(total=0, correct=0))
            counts["total"] += 1
            counts["correct"] += int(set(row["calls"]) == set(expected))
    return dict(schema=_SCHEMA, model=MODEL, bins=bins)


def calibrate_joint(report, table):
    """Attach a smoothed rate and Wilson bounds, never a model-weight probability."""
    if (
        not isinstance(table, dict)
        or table.get("schema") != _SCHEMA
        or table.get("model") != MODEL
        or not isinstance(table.get("bins"), dict)
    ):
        raise ValueError("Expected matching joint HLA calibration table")
    for key, _, row in _strata(report):
        row["confidence"] = None
        if key not in table["bins"]:
            continue
        counts = table["bins"][key]
        if not isinstance(counts, dict):
            raise ValueError("Invalid calibration counts")
        n, k = counts.get("total"), counts.get("correct")
        if type(n) is not int or type(k) is not int or not 0 <= k <= n:
            raise ValueError("Invalid calibration counts")
        if n < 20:
            continue
        z = NormalDist().inv_cdf(0.975)
        mid = (k + z**2 / 2) / (n + z**2)
        half = z * sqrt(k * (1 - k / n) + z**2 / 4) / (n + z**2)
        row["confidence"] = dict(
            total=n, correct=k, estimated_exact=(k + 1) / (n + 2), wilson95=[max(0, mid - half), min(1, mid + half)]
        )
