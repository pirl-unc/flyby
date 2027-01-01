"""Shared likelihood, sample independence and reference projection checks."""

import json
import math
import random
from collections import Counter
from dataclasses import replace

import numpy as np
import pytest

from benchmarks.hla_shared import groups
from flyby.hla_joint import _combine
from flyby.hla_pairs import FragmentEvidence
from flyby.hla_rank import GENES, rank_hla
from flyby.hla_shared import Projection, _likelihood, _panel, _project
from flyby.patient import profile_patient


def fragments(a, b, c=0):
    rows = tuple(np.arange(i * 8, (i + 1) * 8, dtype=np.int32) for i in range(3))
    signatures = Counter({row.tobytes(): n for row, n in zip(rows, (a, b, c), strict=True) if n})
    return FragmentEvidence(rows, np.array(list("abc")), np.zeros(3), np.repeat([a, b, c], 8), signatures)


def combine(specs):
    runs, ranks, evidence = {}, {}, {}
    for key, (role, assay, lead, data) in specs.items():
        runs[key] = dict(specimen=key, role=role, assay=assay, platform="Illumina", covered_sites=100, extraction=key)
        locus = dict(
            status="pair" if len(lead) == 2 else "single",
            calls=list(lead),
            gap=0.1,
            evidence_tie=False,
            screened=[],
            alternatives=[dict(alleles=list(lead), score=1.0, evidence_score=1.0)],
        )
        ranks[key] = dict(loci=dict.fromkeys(GENES, locus))
        evidence[key] = dict.fromkeys(GENES, data)
    result = _combine(runs, ranks, evidence=evidence)
    assert result["consensus"] == _combine(runs, ranks)
    assert "signatures" not in json.dumps(result, allow_nan=False)
    return result["loci"]["HLA-B"]


@pytest.mark.parametrize(
    "source,assay,platform",
    [("normal", "WGS", "ont"), ("normal", "WES", "short"), ("tumor", "WGS", "short"), ("rna", "RNA", "short")],
)
def test_marginal_against_scalar_sum_and_depth_cap(source, assay, platform):
    p = Projection(np.array([70.0, 0.0]), np.array([0.0, 70.0]), np.array([15.0, 15.0]), 100.0, np.zeros(2))
    ll, mean = _likelihood(p, source, assay, platform)
    f = [i / 20 for i in (range(1, 20) if source == "normal" else range(21))]
    w = [1.0] * len(f)
    if source == "normal":
        w = [(x * (1 - x)) ** (5 if assay == "WES" else 10) for x in f]
    if source == "rna":
        w = [1 / math.sqrt((x + 0.025) * (1.025 - x)) for x in f]
    total = balance = 0.0
    for b, probability in [(0, 0.8), (0.01, 0.15), (0.05, 0.05)]:
        error = 1 - (1 - b) * (0.9 if platform == "ont" else 0.99)
        for x, prior in zip(f, w, strict=True):
            mass = probability * prior / sum(w) * (error + (1 - error) * x) ** 70 * error**15
            total += mass
            balance += x * mass
    np.testing.assert_allclose(ll, math.log(total))
    np.testing.assert_allclose(mean, [balance / total, 1 - balance / total])
    deep = replace(p, first=p.first * 10000, second=p.second * 10000, neither=p.neither * 10000, total=1e6)
    np.testing.assert_allclose(_likelihood(deep, source, assay, platform), (ll, mean))


def test_shared_search_reopens_shortlists_and_leave_one_out_removes_discovery():
    # Neither library led with AC. In the normal, C never even reached ranking.
    specs = dict(
        n=("normal", "WGS", "ab", fragments(30, 0, 30)),
        t=("tumor", "WGS", "bc", fragments(35, 0, 30)),
        r=("tumor", "RNA", "a", fragments(50, 0)),
    )
    row = combine(specs)
    assert row == combine(dict(reversed(specs.items())))
    assert row["calls"] == ["a", "c"] and row["status"] == "refined"
    assert row["candidate_sets"] == 6 and row["confidence"] is None
    assert row["leader_support"]["n"]["second_only"] == 30
    assert row["leader_support"]["r"]["first_balance"] > 0.95
    assert row["leave_one_out"]["n"]["status"] == "no_normal_evidence"
    assert "c" not in row["leave_one_out"]["t"]["calls"]
    assert row["leave_one_out"]["r"]["calls"] == row["calls"]
    assert "balance_shift" in row["review_reasons"]
    assert row["balance_comparison"]["exclusive_fraction_delta"]["r"] == pytest.approx(0.5)
    for alt in row["alternatives"]:
        assert set(alt["contributions"]) == set(specs)
        assert alt["score"] == pytest.approx(sum(alt["contributions"].values()) + alt["reference_credit"])


def test_singletons_and_repeated_visits_cannot_erase_the_normal_pair():
    specs = dict(
        n=("normal", "WGS", "ab", fragments(30, 30)),
        t=("tumor", "WGS", "a", fragments(100, 0)),
        r=("tumor", "RNA", "a", fragments(900, 0)),
    )
    full = combine(specs)
    assert full["calls"] == ["a", "b"]
    repeat = combine(dict(specs, t2=specs["t"], r2=specs["r"]))
    assert repeat["leader_support"]["r2"]["weight"] == 0.2
    assert repeat["leader_support"]["t2"]["weight"] == 0.3
    assert repeat["gap"] == pytest.approx(full["gap"])
    assert sum(x["model_weight"] for x in full["alternatives"]) == pytest.approx(1)
    specs["n"] = ("normal", "WGS", "ab", fragments(100, 3))
    row = combine(specs)
    assert row["status"] == "possible_dropout" and not row["calls"]
    assert row["normal_pair_support"]["n"]["second_only"] == 3
    assert row["normal_pair_support"]["t"]["second_only"] == 0
    assert "normal_imbalance" in row["review_reasons"]


def test_weak_normal_support_and_conflict_are_vetoes():
    specs = dict(n=("normal", "WGS", "ab", fragments(3, 0)), t=("tumor", "WGS", "bc", fragments(0, 40, 40)))
    row = combine(specs)
    assert row["status"] == "insufficient_normal_support" and not row["calls"]
    specs["t"] = ("normal", "WES", "bc", fragments(0, 40, 40))
    row = combine(specs)
    assert row["status"] == "normal_conflict" and not row["calls"]
    assert "leader_support" not in row


def test_incomplete_reference_and_low_depth_are_explicit():
    n = ("normal", "WGS", "ab", fragments(10, 10))
    for data, reason in [
        (replace(fragments(5, 5), labels=np.array(list("acc"))), "incomplete_reference"),
        (fragments(1, 1), "low_depth"),
    ]:
        row = combine(dict(n=n, r=("tumor", "RNA", "ab", data)))
        assert row["status"] == "normal_only" and row["excluded_runs"] == {"r": reason}


def test_indistinguishable_templates_never_resolve_a_tie_on_prior_alone():
    data = fragments(30, 0)
    data = replace(data, indices=(data.indices[0],) * 3, diversity=np.array([3.0, 0.0, 1.0]))
    row = combine(dict(n=("normal", "WGS", "ab", data), r=("normal", "RNA", "a", data)))
    assert row["status"] == "unresolved" and not row["calls"]
    assert "evidence_tie" in row["review_reasons"]


def test_coding_suffix_restored_only_from_present_identical_entry():
    base, suffix = "HLA-B*07:02", "HLA-B*07:02N"
    data = fragments(8, 0)
    data = replace(
        data,
        labels=np.array([base, base, "HLA-B*08:01"]),
        indices=(data.indices[0],) * 3,
        coding_templates=(base, "HLA-B*07:02:01:126N", "HLA-B*08:01"),
    )
    names = (base, suffix)
    panel = _panel(data, names, "short")
    assert panel.aliases == (suffix,)
    projected = _project(panel, names)
    assert projected.total == 8
    assert not projected.first.any() and not projected.second.any()
    assert _project(panel, (base, "HLA-B*07:02Q")) is None


def test_restricting_panel_replays_long_windows_when_full_match_disappears():
    words = np.arange(320, dtype=np.int32)
    data = FragmentEvidence(
        (words[:160], words[160:], words),
        np.array(list("abc")),
        np.zeros(3),
        np.full(320, 10),
        Counter({words.tobytes(): 10}),
    )
    panel = _panel(data, tuple("abc"), "ont")
    for names in [tuple("ab"), ("a",), tuple("bc")]:
        actual = _project(panel, names)
        fresh = _project(_panel(data, names, "ont"), names)
        for key in ("first", "second", "neither", "total"):
            np.testing.assert_allclose(getattr(actual, key), getattr(fresh, key))
    p = _project(panel, tuple("ab"))
    assert p.first[1] == p.second[1] == 5 and p.total == 10


def test_capture_is_one_pass_and_identical_with_cached_reference(tmp_path, monkeypatch):
    rng = random.Random(53)
    a, b = ("".join(rng.choices("ACGT", k=2200)) for _ in range(2))
    fasta = tmp_path / "gen.fa"
    fasta.write_text(f">HLA-B*07:02\n{a}\n>HLA-B*08:01\n{b}\n")
    seen = []

    def reads(*args, **kwargs):
        seen.append(1)
        yield from [a, b] * 25

    monkeypatch.setattr("flyby.hla_rank.iter_bam_region_sequences", reads)
    kwargs = dict(assay="wgs", platform="short", genes=["HLA-B"], hla_fasta=fasta)
    single = rank_hla("reads", **kwargs)
    for cache in (None, tmp_path / "index", tmp_path / "index"):
        evidence = {}
        assert rank_hla("reads", **kwargs, hla_cache=cache, _evidence=evidence) == single
        assert sum(evidence["HLA-B"].signatures.values()) == 50
    assert len(seen) == 4


def test_shared_manifest_family_separation_and_mode_validation():
    families = []
    for split, size in (("development", 134), ("reserved", 172), ("rna", 17)):
        rows = groups(split)
        unique = {r["wgs"]["family"] for r in rows.values()}
        assert len(unique) == len(rows) == size
        assert all(not unique.intersection(other) for other in families)
        families.append(unique)
    with pytest.raises(ValueError, match="joint HLA mode"):
        profile_patient("unused", "unused", joint_hla="invalid")


def test_replicated_pair_protected_only_after_fresh_normal_search():
    n = ("normal", "WGS", "ab", fragments(20, 6, 3))
    e = ("normal", "WES", "ab", fragments(20, 6, 3))
    r = ("tumor", "RNA", "ac", fragments(50, 0, 50))
    row = combine(dict(n=n, e=e, r=r))
    assert row["status"] == "normal_consensus"
    assert row["calls"] == ["a", "b"] and row["model_calls"] == ["a", "c"]
    assert row["confirming_normals"] == ["e", "n"] and "replicated_normal_pair" in row["review_reasons"]
    assert row["leave_one_out"]["e"]["calls"] == ["a", "c"]
    assert row["leave_one_out"]["r"]["calls"] == ["a", "b"]
    assert row["normal_pair_support"]["r"]["second_only"] == 0
    assert combine(dict(n=n, e=n, r=r))["status"] == "refined"


def test_technical_replicate_never_enters_the_shared_panel():
    runs = {
        key: dict(specimen=key, role="normal", assay=assay, platform="Illumina", covered_sites=depth, extraction=ext)
        for key, assay, depth, ext in [("a", "WGS", 100, "one"), ("b", "WES", 100, "two"), ("c", "WES", 50, "two")]
    }
    ranks = {}
    for key in runs:
        calls = ["a", "b"] if key != "c" else ["b", "c"]
        locus = dict(
            status="pair",
            calls=calls,
            gap=0.1,
            evidence_tie=False,
            alternatives=[dict(alleles=calls, score=1.0, evidence_score=1.0)],
        )
        ranks[key] = dict(loci=dict.fromkeys(GENES, locus))
    data = {key: dict.fromkeys(GENES, fragments(10, 10, 70)) for key in runs}
    result = _combine(runs, ranks, evidence=data)
    assert result["excluded_replicates"] == ["c"]
    assert all(x["candidate_sets"] == 3 and x["calls"] == ["a", "b"] for x in result["loci"].values())
