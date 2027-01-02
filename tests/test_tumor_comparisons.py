"""Longitudinal sensitivity checks and parity against scalar observation states."""

import math

import numpy as np
import pytest
import yaml

from flyby.console import summary
from flyby.models import Variant
from flyby.patient import _manifest
from flyby.trajectories import _comparisons, _observation


def compare(positive, zero, source, target, *, swapped=False, chrom="chr1"):
    site = Variant(chrom, 100, "A", "T")
    rows = [dict(marker=site.mutation_id, normal="low_normal_support")]
    runs = dict(a=dict(specimen="A", purity=source), b=dict(specimen="B", purity=target))
    counts = dict(a={site.mutation_id: positive}, b={site.mutation_id: zero})
    return next(_comparisons(rows, [site], ["b", "a"] if swapped else ["a", "b"], runs, counts))


def test_same_zero_can_be_inconclusive_in_a_dilute_biopsy():
    assert compare((100, 40), (100, 0), None, None)["left_only"] == 1
    for swapped in (True, False):
        field = "right_only" if swapped else "left_only"
        dilute = compare((100, 40), (100, 0), 0.8, 0.02, swapped=swapped)
        assert dilute[field] == 0 and dilute["inconclusive_other"] == 1
        assert len(dilute["purity_limited_markers"]) == 1
        deep = compare((100, 40), (2000, 0), 0.8, 0.02, swapped=swapped)
        assert deep[field] == 1 and deep["purity_limited_markers"] == []
    assert compare((100, 40), (2000, 0), 0.8, 0.02, chrom="chrX")["inconclusive_other"] == 1
    assert compare((100, 3), (100, 0), None, 1)["inconclusive_other"] == 1
    assert compare((100, 40), (100, 1), 0.8, 0.02)["inconclusive_other"] == 1
    assert compare((100, 40), (0, 0), 0.8, 0.02)["inconclusive_other"] == 1
    assert compare((100, 40), (100, 3), 0.8, 0.02)["shared"] == 1


@pytest.mark.parametrize("target", [0.01, 0.02, 0.05, 0.10, 0.25, 0.45, 0.75, 1])
def test_detectability_boundary_for_clonal_single_copy(target):
    # The source lower bound exceeds purity/2 so the single-copy ceiling binds.
    critical = math.ceil(math.log(0.05) / math.log1p(-min(target / 2, 0.05)))
    for depth, expected in ((critical - 1, 0), (critical, 1)):
        result = compare((100, 40), (depth, 0), 0.4, target)
        assert result["left_only"] == expected


def test_randomized_vectorized_comparisons_preserve_legacy_categories():
    rng = np.random.default_rng(36)
    sites = [Variant("chr1", i + 1, "A", "T") for i in range(1500)]
    runs = {x: dict(specimen=x) for x in "abc"}
    runs["c"]["specimen"] = "b"
    rows = []
    counts = {x: {} for x in runs}
    categories = ["shared", "left_only", "right_only", "inconclusive_other", "neither_supported", "excluded_normal"]
    expected = dict.fromkeys(categories, 0)
    for site in sites:
        marker = site.mutation_id
        states = []
        for key in runs:
            n = int(rng.choice([0, 14, 15, 25, 58, 59, 100, 500]))
            alt = int(rng.binomial(n, rng.choice([0, 0.02, 0.2])))
            counts[key][marker] = (n, alt)
            states.append(_observation(n, alt)["state"])
        ok = rng.random() > 0.1
        rows.append(dict(marker=marker, normal="low_normal_support" if ok else "normal_trace"))
        a, b = states[:2]
        if not ok:
            label = "excluded_normal"
        elif a == b == "supported":
            label = "shared"
        elif (a, b) == ("supported", "zero_below_5pct"):
            label = "left_only"
        elif (a, b) == ("zero_below_5pct", "supported"):
            label = "right_only"
        else:
            label = "inconclusive_other" if "supported" in (a, b) else "neither_supported"
        expected[label] += 1
    original = list(_comparisons(rows, sites, list(runs), runs, counts))
    assert len(original) == 2 and original[0] == dict(left="a", right="b", **expected)
    for key, purity in zip(runs, [0.7, 0.06, 0.1], strict=True):
        runs[key]["purity"] = purity
    for before, after in zip(original, _comparisons(rows, sites, list(runs), runs, counts), strict=True):
        assert sum(after[k] for k in categories) == len(rows)
        assert after["left_only"] <= before["left_only"] and after["right_only"] <= before["right_only"]
        assert after["inconclusive_other"] == before["inconclusive_other"] + len(after["purity_limited_markers"])


@pytest.mark.parametrize(
    "role,assay,purity",
    [
        ("normal", "WGS", 0.5),
        ("tumor", "RNA", 0.5),
        ("tumor", "scRNA", 0.5),
        *(("tumor", "WES", x) for x in [0, 1.1, -0.3, True, "0.3", float("nan"), float("inf")]),
    ],
)
def test_purity_rejected_on_invalid_run(tmp_path, role, assay, purity):
    path = tmp_path / "case.yaml"
    run = dict(id="run", path="unused", platform="ILMN", assay=assay, purity=purity)
    path.write_text(
        yaml.safe_dump(dict(patient_id="case", build="GRCh38", samples=[dict(id="s", role=role, runs=[run])]))
    )
    with pytest.raises(ValueError, match="purity"):
        _manifest(path, None)


def test_terminal_orders_tumor_dna_by_day_and_reverses_counts():
    pair = compare((100, 40), (100, 0), 0.6, 0.7)
    report = dict(
        specimens=[dict(id="A", visit="late"), dict(id="B", visit="early")],
        visits=[dict(id="late", day=120), dict(id="early", day=0)],
        runs=[dict(id="a", specimen="A"), dict(id="b", specimen="B")],
        review_required=False,
        status_counts={"match": 1},
        somatic=dict(status="observed", markers=[{}], tumor_dna_pairs=[pair]),
    )
    output = summary("patient", report)
    (row,) = [line for line in output.splitlines() if line.startswith("#")]
    assert row.split() == ["#2", "d0", "#1", "d120", "0", "0", "1", "0", "0", "0"]
