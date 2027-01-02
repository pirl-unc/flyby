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


def test_identical_ranked_pairs_survive_a_model_reversal():
    # C was a screened candidate. Both independent rankers called AB.
    runs = dict(
        n=dict(role="normal", assay="WES", platform="Illumina", extraction="n", specimen="n", covered_sites=100),
        x=dict(role="normal", assay="WGS", platform="ONT", extraction="x", specimen="n", covered_sites=100),
    )
    row = dict(
        status="pair",
        calls=["a", "b"],
        alternatives=[dict(alleles=["a", "b"], score=1.0, evidence_score=1.0)],
        gap=0.02,
        evidence_tie=False,
        screened=[dict(alleles=["a", "c"], reciprocal_gain=10)],
    )
    ranks = {k: dict(loci=dict.fromkeys(GENES, row)) for k in runs}
    data = {k: dict.fromkeys(GENES, fragments(40, 9, 40)) for k in runs}
    result = _combine(runs, ranks, evidence=data)
    decision = result["loci"]["HLA-A"]
    assert decision["calls"] == ["a", "b"] and decision["model_calls"] == ["a", "c"]
    assert "independent_pair_agreement" in decision["review_reasons"]
    assert result["review_loci"] == list(GENES)
    assert decision["normal_pair_support"]["n"]["second_only"] == 9


def test_single_name_is_partial_when_an_ont_partner_lacks_confirmation():
    runs = dict(
        n=dict(role="normal", assay="WES", platform="Illumina", extraction="n", specimen="n", covered_sites=100),
        x=dict(role="normal", assay="WGS", platform="ONT", extraction="x", specimen="n", covered_sites=100),
    )

    def rank(names):
        row = dict(
            status="pair" if len(names) == 2 else "single",
            calls=list(names),
            gap=0.02,
            evidence_tie=False,
            screened=[],
            alternatives=[dict(alleles=list(names), score=1.0, evidence_score=1.0)],
        )
        return dict(loci=dict.fromkeys(GENES, row))

    ranks = dict(n=rank("a"), x=rank("ab"))
    data = dict(n=dict.fromkeys(GENES, fragments(80, 0)), x=dict.fromkeys(GENES, fragments(8, 2)))
    result = _combine(runs, ranks, evidence=data)
    decision = result["loci"]["HLA-B"]
    assert decision["calls"] == ["a"] and decision["status"] == "partial_normal"
    assert decision["model_status"] == "possible_dropout"
    assert "unconfirmed_partner" in decision["review_reasons"]
    ranks["x"] = rank("bc")
    assert not _combine(runs, ranks, evidence=data)["loci"]["HLA-B"]["calls"]


def test_unranked_normal_needs_measured_support_and_ranked_rna():
    runs = dict(
        n=dict(role="normal", assay="WGS", platform="Illumina", extraction="n", specimen="n", covered_sites=100),
        r=dict(role="tumor", assay="RNA", platform="Illumina", extraction="r", specimen="r", covered_sites=100),
    )
    fallback = dict(status="fallback", calls=["a"])
    single = dict(status="single", calls=["a"], alternatives=[dict(alleles=["a"], score=1.0, evidence_score=1.0)])
    ranks = dict(n=dict(loci=dict.fromkeys(GENES, fallback)), r=dict(loci=dict.fromkeys(GENES, single)))
    data = {k: dict.fromkeys(GENES, fragments(7, 0)) for k in runs}
    result = _combine(runs, ranks, evidence=data)
    row = result["loci"]["HLA-A"]
    assert row["calls"] == ["a"] and row["status"] == "partial_normal"
    assert row["partial_support"] == {"r": 7, "n": 7} and row["confidence"] is None
    assert not result["consensus"]["loci"]["HLA-A"]["calls"]
    data["n"] = dict.fromkeys(GENES, fragments(1, 0))
    assert not _combine(runs, ranks, evidence=data)["loci"]["HLA-A"]["calls"]


def test_review_uses_independent_ranks_and_omission_even_at_high_weight():
    from flyby.hla_shared import review

    runs = dict(n=dict(source="normal", technology="short"), r=dict(source="rna", technology="short"))
    loci = dict(n=dict(status="pair", calls=["a", "b"]), r=dict(status="pair", calls=["a", "c"]))
    decision = dict(
        basis="shared_fragments",
        calls=["b", "c"],
        review_reasons=[],
        alternatives=[dict(model_weight=1.0)],
        leader_support=dict(n={}, r={}),
        leave_one_out=dict(
            n=dict(status="no_normal_evidence", calls=[]), r=dict(status="normal_only", calls=["a", "b"])
        ),
    )
    review(decision, runs, loci)
    assert set(decision["review_reasons"]) == {"no_independent_pair", "library_sensitive"}
    decision.update(review_reasons=[], calls=["a", "b"], alternatives=[dict(model_weight=0.93)])
    review(decision, runs, loci)
    assert decision["review_reasons"] == ["competing_model_weight"]


def test_added_assay_scores_paired_gains_losses_and_high_weight_errors(tmp_path, monkeypatch):
    from benchmarks import hla_shared

    def reports(names):
        return dict(loci={g: dict(calls=[k], status="single") for g, k in zip(GENES, names, strict=True)})

    assays = dict(wes=reports("aaa"), wgs=reports("aba"), rna=reports("bab"))
    loci = {}
    for gene, call in zip(GENES, ("ab", "bc", "ac"), strict=True):
        loci[gene] = dict(
            calls=list(call),
            status="supported",
            alternatives=[dict(alleles=list(call), model_weight=0.99)],
            leave_one_out=dict(wgs=dict(calls=["b"]), wes=dict(calls=["a"]), rna=dict(calls=["a"])),
        )
    result = dict(loci=loci, review_loci=["HLA-A"], shared_seconds=0.1, independent=assays, consensus=reports("aaa"))
    (tmp_path / "donor.json").write_text(json.dumps(result))
    monkeypatch.setattr(hla_shared, "check", lambda *_: None)
    truth = {"donor": {"HLA-A": {"a"}, "HLA-B": {"b"}, "HLA-C": None}}
    scores = hla_shared.score({"donor": assays}, tmp_path, truth)
    assert scores["add_rna/wes"] == dict(loci=2, before=1, after=1, gains=1, losses=1)
    assert scores["add_rna/both"] == dict(loci=2, before=1, after=0, gains=0, losses=1)
    assert scores["added_assay_pp_95"]["add_rna/both"] == [-50, -50]
    assert scores["high_weight_pairs"] == dict(loci=2, flagged=1, incorrect=2, unflagged_incorrect=1)


def test_followup_pairs_existing_dna_with_new_rna():
    genomic = {**groups("development"), **groups("reserved")}
    followup = groups("followup")
    assert len(followup) == 75
    assert followup.keys() <= genomic.keys()
    assert not (followup.keys() & (groups("pilot").keys() | groups("rna").keys()))
    assert len({row["rna"]["family"] for row in followup.values()}) == len(followup)
    for donor, row in followup.items():
        for assay in ("wes", "wgs"):
            assert row[assay] == genomic[donor][assay]
        assert row["rna"]["source"].split("/")[-1].startswith(donor + ".")
        assert row["rna"]["build"] == "GRCh37" and int(row["rna"]["mapped"]) > 0
