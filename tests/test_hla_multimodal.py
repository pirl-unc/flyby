import csv
import json
import random
from pathlib import Path

import numpy as np
import pytest

from benchmarks.hla_assays import load_truth
from flyby import rank_hla
from flyby.hla_index import indexed_locus
from flyby.hla_joint import _combine, _decide, _representatives
from flyby.hla_rank import GENES
from flyby.hla_ranking import Ranking
from flyby.hla_realign import _distance_lookup, recheck


def test_duplicate_typing_rows_retain_whole_pairs_and_reject_conflicts(tmp_path):
    path = tmp_path / "truth"
    missing = '"d" "g" "0000" "0000" "07:02" "0000"\n'
    first = '"d" "g" "01:01" "02:01" "0000" "08:01"\n'
    for rows in (missing + first, first + missing):
        path.write_text(rows)
        truth = load_truth(path)["d"]
        assert truth["HLA-A"] == {"HLA-A*01:01", "HLA-A*02:01"}
        assert truth["HLA-B"] is None  # never combine separate unresolved genotypes
    path.write_text(first + first.replace("02:01", "03:01"))
    with pytest.raises(ValueError, match="Conflicting"):
        load_truth(path)


def test_reference_index_roundtrip_rebuild_and_no_sample_data(tmp_path, monkeypatch):
    rng = random.Random(23)
    a, b = ("".join(rng.choices("ACGT", k=2000)) for _ in range(2))
    fasta = tmp_path / "panel.fa"
    fasta.write_text(f">HLA-B*07:02\n{a}\n>HLA-B*08:01\n{b}\n")
    reads = [a, b] * 40
    monkeypatch.setattr("flyby.hla_rank.iter_bam_region_sequences", lambda *args, **kw: iter(reads))
    cache = tmp_path / "cache"

    def rank(folder=None):
        return rank_hla("test.bam", assay="wes", platform="short", hla_fasta=fasta, hla_cache=folder, genes=["HLA-B"])

    baseline = rank()
    assert baseline["loci"]["HLA-B"]["status"] == "pair"
    assert rank(cache) == baseline
    (archive,) = cache.glob("*.npz")
    before = archive.read_bytes()
    indexed_locus.cache_clear()
    with monkeypatch.context() as m:

        def unavailable(*args):
            raise AssertionError("Parsed a FASTA on a cache hit")

        m.setattr("flyby.hla_typing.load_hla_panel", unavailable)
        assert rank(cache) == baseline
        reads.clear()
        assert rank(cache)["loci"]["HLA-B"]["status"] == "insufficient"
        assert archive.read_bytes() == before
    archive.write_bytes(before[:90])
    indexed_locus.cache_clear()
    reads.extend([a, b] * 40)
    assert rank(cache) == baseline
    assert archive.stat().st_size > 90
    fasta.write_text(f">HLA-B*07:02\n{b}\n>HLA-B*08:01\n{a}\n")
    assert rank(cache) == rank() != baseline
    assert len(list(cache.glob("*.npz"))) == 2


def test_reference_index_cannot_deserialize_objects(tmp_path):
    fasta = tmp_path / "p.fa"
    fasta.write_text(">HLA-A*01:01\n" + "ACGT" * 50)
    locus = indexed_locus(tmp_path, fasta, "test", "HLA-A")
    (archive,) = tmp_path.glob("*.npz")
    np.savez(archive, identity=np.array({"test": "bad"}, dtype=object))
    indexed_locus.cache_clear()
    renewed = indexed_locus(tmp_path, fasta, "test", "HLA-A")
    assert renewed.references == locus.references
    assert not renewed.indices[0].flags.writeable
    with np.load(archive, allow_pickle=False) as data:
        assert data["identity"].item() == archive.stem


def test_indexed_distances_match_both_strands_full_edlib():
    align = pytest.importorskip("edlib").align
    rng = random.Random(535)
    ref = "".join(rng.choices("ACTG", k=500))
    refs = [ref, ref[:83] + "AT" + ref[85:], "C" * 200, ref[125:]]
    distances = _distance_lookup(refs, align)
    complement = str.maketrans("ACGT", "TGCA")
    for n in (35, 63, 64, 75, 151):
        for p in (0, 12, 70, 125, 500 - n):
            query = ref[p : p + n]
            for _ in range(6):
                reverse = query.translate(complement)[::-1]
                expected = [min(4, *(align(q, t, mode="HW")["editDistance"] for q in (query, reverse))) for t in refs]
                for q in [query, reverse]:
                    np.testing.assert_array_equal(distances(q), expected)
                i = rng.randrange(len(query))
                query = query[:i] + rng.choice(["", "T", "GA"]) + query[i + 1 :]
    assert distances("C" * 64)[2] == 0


def rank_pairs(extra_reads=3, extra_words=1, tied=False):
    ranking = Ranking(1)
    lead = np.arange(4)
    score = np.eye(4)
    score[0, 1:4] = [1.3, 1.29, 1.28]
    reads = np.full((4, 4), 20.0)
    words = np.full((4, 4), 10.0)
    reads[0, 2] += extra_reads
    words[0, 2] += extra_words
    if tied:
        reads[0, 3], words[0, 3] = reads[0, 2], words[0, 2]
    ranking.record(
        np.array(list("abcd")),
        score,
        score > 0,
        reads,
        reads,
        words,
        words,
        score > 0,
        1000,
        20,
        templates=[str(i) for i in lead],
    )
    return ranking


def test_prior_check_precedes_truncation_and_needs_both_improvements(monkeypatch):
    for rank in (rank_pairs(2), rank_pairs(3, 0.99), rank_pairs(tied=True)):
        assert rank.challenger is None
    rank = rank_pairs()
    locus = rank.finish({"a": "0", "b": "1"})
    assert len(locus["alternatives"]) == 1
    monkeypatch.setattr("flyby.hla_realign._losses", lambda fragments, pairs: (5, [8, 1]))
    for wes in (False, True):
        out = recheck(
            locus, rank.templates, dict(zip("0123", "ACGT", strict=True)), [], challenger=rank.challenger, wes=wes
        )
        assert out["calls"] == ["a", "c"] and out["basis"] == "sequence_evidence"
        assert locus["calls"] == ["a", "b"]


def normal(key, assay="WGS", platform="Illumina", **kw):
    return dict(
        dict(assay=assay, role="normal", platform=platform, specimen="blood", extraction=key, covered_sites=100), **kw
    )


def result(names, depth, gap=0.015, gain=30):
    calls = list(names)
    return dict(
        calls=calls,
        status="single" if len(names) == 1 else "pair",
        best_singleton_fragments=depth,
        evidence_tie=False,
        gap=gap,
        screened=[],
        alternatives=[dict(alleles=calls, score=1.0, evidence_score=1.0, reciprocal_gain=gain, word_gain=30)],
    )


def test_independent_wgs_platforms_have_one_vote_per_extraction_and_technology():
    runs = dict(
        a=normal("a"),
        b=normal("b", platform="ONT"),
        c=normal("a", platform="HiFi"),
        d=normal("d", platform="Nanopore"),
        e=normal("e", platform="unknown"),
    )
    assert set(_representatives(runs)) == {"a", "b"}
    runs["e"]["covered_sites"] += 1
    assert set(_representatives(runs)) == {"e"}


def test_partial_evidence_never_votes_for_an_unobserved_partner():
    runs = dict(o=normal("o", platform="ONT"), e=normal("e", "WES"))
    loci = dict(o=result("a", 10), e=result("ab", 500))
    ranks = {k: {"loci": dict.fromkeys(GENES, v)} for k, v in loci.items()}
    combined = _combine(runs, ranks)
    answer = combined["loci"]["HLA-A"]
    assert answer["calls"] == ["a", "b"] and answer["basis"] == "partial_normal_match"
    assert answer["partial_normals"] == ["o"] and answer["confirming_normals"] == ["e"]
    assert answer["leave_one_out"]["e"]["calls"] == ["a"]
    assert combined["review_loci"] == list(GENES)
    for other in (result("a", 30), result("c", 10)):
        assert not _decide(runs, dict(loci, o=other))["changed"]
    for override in (dict(role="tumor"), dict(assay="RNA"), dict(extraction="o")):
        assert not _decide(dict(runs, e=dict(runs["e"], **override)), loci)["changed"]


def test_rechecked_pair_needs_independent_normal_and_cannot_outvote_conflict():
    runs = dict(w=normal("w"), e=normal("e", "WES"))
    revised = dict(result("ab", 500, gap=0.003), realignment=dict(calls=list("ac"), status="revised"))
    loci = dict(w=revised, e=result("ac", 250))
    answer = _decide(runs, loci)
    assert answer["basis"] == "confirmed_realignment" and answer["calls"] == list("ac")
    assert answer["normal_calls"] == list("ab")
    assert not _decide(dict(runs, e=normal("e", role="tumor")), loci)["changed"]
    assert not _decide(dict(runs, e=normal("w", "WES")), loci)["changed"]
    assert _decide(runs, dict(loci, w=dict(revised, gap=0.03)))["status"] == "normal_conflict"
    assert json.loads(json.dumps(loci))["w"]["calls"] == list("ab")


def test_run_differences_keep_tumor_partial_and_replicate_conflict_visible():
    runs = dict(
        w=normal("w"),
        e=normal("e", "WES"),
        r=normal("r", "RNA", role="tumor", specimen="lesion"),
        t=normal("t", role="tumor", specimen="lesion"),
        x=normal("t", role="tumor", specimen="lesion"),
    )
    loci = dict(w=result("ab", 500), e=result("ab", 100), r=result("b", 60), t=result("ab", 80), x=result("ac", 20))
    report = _combine(runs, {k: {"loci": dict.fromkeys(GENES, v)} for k, v in loci.items()})
    comparisons = report["loci"]["HLA-B"]["run_comparisons"]
    assert report["differing_loci"] == list(GENES)
    assert report["excluded_replicates"] == ["x"]
    assert comparisons["r"] == dict(status="partial", joint_only=["a"], run_only=[])
    assert comparisons["x"] == dict(status="discordant", joint_only=["b"], run_only=["c"])
    assert comparisons["t"]["status"] == "same_set"
    assert report["loci"]["HLA-B"]["calls"] == ["a", "b"]


def test_frozen_cohorts_and_unseen_families():
    from benchmarks.hla_multimodal import COHORTS, samples

    previous = set()
    for name in ("hla_validation", "hla_b", "hla_realign", "hla_exomes", "hla_vienna"):
        with Path(f"benchmarks/{name}.tsv").open() as handle:
            previous.update(r["family"] for r in csv.DictReader(handle, delimiter="\t"))
    assert {k: len(samples(k)) for k in COHORTS} == dict(
        new=42, additional=106, paired=82, vienna=37, long=39, catalog=40
    )
    fresh = {r["wgs"]["family"] for r in samples("new").values()}
    assert len(fresh) == 42 and fresh.isdisjoint(previous)
    for cohort in COHORTS:
        for d, group in samples(cohort).items():
            assert len({r["family"] for r in group.values()}) == 1
            assert all(r["donor"] == d and int(r["mapped"]) > 0 for r in group.values())
            if cohort != "new":
                assert group["wgs"]["family"] not in fresh


def test_single_ranked_tie_does_not_become_a_resolved_singleton():
    runs = dict(w=normal("w"), e=normal("e", "WES"))
    loci = dict(w=dict(result("a", 50), status="tied"), e=dict(status="insufficient", calls=[]))
    decision = _decide(runs, loci)
    assert decision["status"] == "unresolved" and decision["calls"] == []
    assert decision["normal_calls"] == ["a"]


def test_rank_wgs_realign_only_checks_b_and_preserves_baseline(tmp_path, monkeypatch):
    fasta = tmp_path / "test.fa"
    fasta.write_text("".join(f">HLA-{g}*01:01\n" + "TGCA" * 400 + "\n" for g in "ABC"))
    monkeypatch.setattr("flyby.hla_rank.iter_bam_region_sequences", lambda *a, **kw: iter(()))
    kwargs = dict(assay="wgs", platform="short", hla_fasta=fasta)
    base = rank_hla("x", **kwargs)
    updated = rank_hla("x", **kwargs, realign=True)
    assert updated["loci"]["HLA-B"].pop("realignment")["status"] == "skipped"
    assert updated == base
    with pytest.raises(ValueError, match="HLA-B"):
        rank_hla("x", **kwargs, realign=True, genes=["HLA-A"])
