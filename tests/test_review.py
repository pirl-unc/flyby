"""Regression checks for interacting visit, HLA and screening changes."""

import json
import random
from pathlib import Path

import numpy as np
import pytest
import yaml
from test_patient_evidence import patient_inputs, synthetic_counts, write_vcf

from flyby import fit_joint_calibration, library_cache
from flyby.hla_joint import _replicated_conflict
from flyby.hla_rank import rank_hla
from flyby.hla_shared import MODEL, _protect_agreement, review
from flyby.mixture import estimate_mixture
from flyby.models import Variant
from flyby.patient import _manifest, _verified, profile_patient
from flyby.reliability import calibrate_joint
from flyby.trajectories import _comparisons
from flyby.visits import _segments


def test_verified_requires_all_direct_matches_and_no_warnings():
    runs = dict(a=1, b=2, c=3)
    ab = dict(left="a", right="b", status="match")
    ac = dict(left="a", right="c", status="insufficient")
    bc = dict(left="b", right="c", status="insufficient")
    assert _verified(runs, [ab, ac, bc]) == dict(a=1, b=2)
    for status in ("match", "review", "conflict", "unknown"):
        assert not _verified(runs, [ab, ac, dict(bc, status=status)])
    assert not _verified(runs, [dict(ab, status="insufficient"), ac, bc])


def test_incremental_subset_has_no_access_to_unverified_run(tmp_path, monkeypatch):
    path, panel = patient_inputs(tmp_path)
    cache = tmp_path / "cache"
    normal, _ = synthetic_counts(np.full(800, 0.5))
    seen, pileups, ranked = [], [], []

    def fingerprint(bam, *args):
        seen.append(bam.stem)
        return normal if bam.stem != "R03" else normal * 0

    def pileup(bam, sites, **kwargs):
        pileups.append((bam.stem, [v.pos for v in sites]))
        return {"bulk": {v.mutation_id: (50, 0) for v in sites}}

    def rank(bam, **kwargs):
        ranked.append(bam.stem)
        return dict(loci={g: dict(status="insufficient", calls=[]) for g in ("HLA-A", "HLA-B", "HLA-C")})

    monkeypatch.setattr("flyby.patient.fingerprint", fingerprint)
    monkeypatch.setattr("flyby.trajectories.pileup_counts", pileup)
    monkeypatch.setattr("flyby.hla_joint.rank_hla", rank)
    opts = dict(evidence_cache=cache, joint_hla="shared", track_somatic=True)
    write_vcf(tmp_path / "first.vcf", [1, 2])
    early = profile_patient(path, panel, as_of_day=5, **opts)
    assert early["joint_hla"]["status"] == "blocked_identity" and not ranked
    assert not pileups and seen == ["R01", "R02", "R03"]
    opts.update(verified_subset=True)
    safe = profile_patient(path, panel, as_of_day=5, **opts)
    assert safe["review_required"] and safe["verified_subset"] == dict(included=["R01", "R02"], excluded=["R03"])
    assert ranked == ["R01", "R02"] and len(seen) == 3
    assert pileups == [("R01", [1, 2]), ("R02", [1, 2])]
    write_vcf(tmp_path / "later.vcf", [2, 3])
    pileups.clear()
    late = profile_patient(path, panel, **opts)
    assert seen[3:] == ["R08"]
    assert pileups == [("R01", [3]), ("R02", [3]), ("R08", [1, 2, 3])]
    assert "R03" not in json.dumps(late["somatic"]) and "R03" not in json.dumps(late["joint_hla"])
    assert late == profile_patient(path, panel, **dict(opts, evidence_cache=None))
    seen.clear()
    (tmp_path / "example/R02.cram").write_bytes(b"changed")
    (tmp_path / "example/R01.cram.crai").touch()
    profile_patient(path, panel, **opts)
    assert seen == ["R01", "R02"]
    assert not any(f.stat().st_mode & 0o077 for f in cache.glob("*.gz"))


def test_fragment_cache_exact_replay_and_recovery(tmp_path, monkeypatch):
    rng = random.Random(33)
    a, b = ("".join(rng.choices("ACGT", k=1500)) for _ in range(2))
    fasta, bam = tmp_path / "ref.fa", tmp_path / "data.bam"
    fasta.write_text(f">HLA-B*07:02\n{a}\n>HLA-B*08:01\n{b}\n")
    bam.touch()
    seen = []

    def sequences(*args, **kwargs):
        seen.append(1)
        yield from [a, b] * 10

    monkeypatch.setattr("flyby.hla_rank.iter_bam_region_sequences", sequences)
    opts = dict(assay="wgs", platform="ILMN", genes=["HLA-B"], hla_fasta=fasta, _library_cache=tmp_path)
    first, second = {}, {}
    report = rank_hla(bam, **opts, _evidence=first)
    assert report == rank_hla(bam, **opts, _evidence=second)
    assert seen == [1] and first["HLA-B"].signatures == second["HLA-B"].signatures
    np.testing.assert_array_equal(first["HLA-B"].depth, second["HLA-B"].depth)
    file = next(tmp_path.glob("hla-*.gz"))
    file.write_bytes(file.read_bytes()[:12])
    assert library_cache.load(file) is None
    assert report == rank_hla(bam, **opts) and len(seen) == 2
    rank_hla(bam, **dict(opts, platform="ont"))
    assert len(seen) == 3


def test_copy_number_and_marker_sensitivity(tmp_path):
    filename = tmp_path / "cn.tsv"
    header = "chrom\tstart\tend\tcn_major\tcn_minor\n"
    filename.write_text(header + "1\t1\t50\t4\t0\n1\t51\t100\t0\t0\n")
    segments = _segments(filename)
    sites = [Variant("chr1", i, "A", "T") for i in (50, 51, 101)]
    rows = [dict(marker=s.mutation_id, normal="low_normal_support", runs=dict(a={}, b={})) for s in sites]
    runs = dict(a=dict(specimen="A", purity=0.8), b=dict(specimen="B", purity=0.1))
    counts = dict(a={s.mutation_id: (100, 30) for s in sites}, b={s.mutation_id: (130, 0) for s in sites})
    baseline = next(_comparisons(rows, sites, runs, runs, counts))
    result = next(_comparisons(rows, sites, runs, runs, counts, {"a": segments}))
    assert baseline["left_only"] == 3 and result["inconclusive_other"] == 3
    assert rows[0]["runs"]["a"]["ccf_by_multiplicity"] == pytest.approx([0.3375, 1.35])
    assert "ccf_by_multiplicity" not in rows[1]["runs"]["a"]
    assert rows[2]["runs"]["a"]["copy_number"] is None
    filename.write_text(header + "1\t1\t50\t4\t0\n1\t50\t100\t1\t1\n")
    with pytest.raises(ValueError, match="Overlapping"):
        _segments(filename)


def test_visit_context_respects_availability_and_matches_orthogonal_inputs(tmp_path, monkeypatch):
    case = yaml.safe_load(Path("examples/case.yaml").read_text())
    path, panel = patient_inputs(tmp_path)
    normal, _ = synthetic_counts(np.full(800, 0.5))
    monkeypatch.setattr("flyby.patient.fingerprint", lambda *args: normal)
    for sample in case["samples"]:
        for run in sample["runs"]:
            (tmp_path / run["path"]).touch()
    for i, sample in enumerate(case["samples"][1:]):
        dna, rna = sample["runs"][:2]
        dna.pop("somatic_vcf", None)
        dna.update(cn_segments=f"{i}.tsv", sv_vcf="sv.vcf", purity_available_day=130, cn_available_day=130)
        rna["expression_tpm"] = f"{i}.tpm"
        cn = "2\t0" if i else "1\t1"
        (tmp_path / f"{i}.tsv").write_text(f"chrom\tstart\tend\tcn_major\tcn_minor\n1\t1\t30\t{cn}\n")
        (tmp_path / f"{i}.tpm").write_text(f"gene_symbol\ttpm\nB2M\t{2 * i + 1}\nGENE{i}\t7\n")
    (tmp_path / "sv.vcf").write_text(
        "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n1\t2\tx\tN\t<DEL>\t.\tPASS\tSVTYPE=DEL;END=9;SUPPORT=4\n"
    )
    path.write_text(yaml.safe_dump(case))
    before = _manifest(path, 129)
    assert "cn_segments" not in before["runs"]["genome"] and "purity" not in before["runs"]["genome"]
    early = profile_patient(path, panel, as_of_day=120, track_somatic=True)
    assert "expression" not in json.dumps(early["somatic"])
    (pair,) = profile_patient(path, panel, track_somatic=True)["somatic"]["visit_comparisons"]
    dna, rna = pair["comparisons"]
    assert pair["days"] == [0, 120] and dna["breakpoints"]["shared_exact"] == 1
    assert dna["copy_number"] == dict(compared_bp=30, total_changed_bp=0, allele_specific_changed_bp=30)
    assert rna["expression"]["shared_genes"] == 1
    assert rna["expression"]["largest_changes"][0]["log2_change"] == 1.0


def test_no_rna_only_suffix_and_no_false_confidence():
    original, proposed = ["a", "b"], ["a", "cQ"]
    runs = dict(n=dict(source="normal", technology="short"), r=dict(source="rna", technology="short"))
    loci = dict(n=dict(calls=original, status="pair", evidence_tie=True), r=dict(calls=proposed, status="pair"))
    row = dict(status="refined", calls=proposed, normal_calls=original, review_reasons=[])
    decision = _protect_agreement(row, runs, loci, runs)
    assert decision["calls"] == original and decision["model_calls"] == proposed
    assert decision["review_reasons"] == ["rna_expression_suffix"]
    row.update(
        basis="shared_fragments",
        alternatives=[dict(model_weight=1)],
        leader_support=dict(n=dict(first_only=100, second_only=100, neither=20, both=0)),
        leave_one_out=dict(n=dict(status="no_normal_evidence")),
    )
    review(row, runs, loci)
    assert {"unexplained_fragments", "library_evidence_tie"} <= set(row["review_reasons"])


def test_disjoint_and_deep_ont_conflicts_stay_blocked():
    runs = {
        k: dict(assay=a, source="normal", technology=t, extraction=k)
        for k, a, t in [("n", "WGS", "short"), ("e", "WES", "short"), ("x", "WGS", "ont")]
    }
    loci = {k: dict(calls=["a", "b"], status="pair") for k in runs}
    decision = dict(status="normal_conflict", calls=[], normal_calls=["a", "b"])
    for names, depth in [(["c", "d"], 12), (["a", "d"], 120)]:
        loci["x"] = dict(calls=names, alternatives=[dict(fragments=depth)])
        assert _replicated_conflict(runs, loci, decision, None) is decision


def test_joint_calibration_donor_counts_and_reference_matching():
    calls = ["HLA-B*01:01", "HLA-B*02:01"]
    locus = dict(status="supported", calls=calls, alternatives=[dict(model_weight=0.99)])
    method = dict(model="s", build="GRCh38", sha256="X", rescue=False)
    rank = dict(assay="wes", platform="short", method=method, loci={"HLA-B": {}})
    joint = dict(
        model=MODEL,
        status="provisional",
        representatives=["n"],
        review_loci=[],
        independent={"n": rank},
        loci={"HLA-B": locus},
    )
    report = dict(specimens=[dict(id="s", role="normal")], runs=[dict(id="n", specimen="s")], joint_hla=joint)
    cases = [(dict(report, patient_id=str(i)), {"HLA-B": calls if i < 18 else calls[:1]}) for i in range(20)]
    with pytest.raises(ValueError, match="one calibration"):
        fit_joint_calibration([cases[0], cases[0]])
    calibrate_joint(report, fit_joint_calibration(cases[:-1]))
    assert locus["confidence"] is None
    table = fit_joint_calibration(cases)
    calibrate_joint(report, table)
    assert locus["confidence"]["estimated_exact"] == pytest.approx(19 / 22)
    assert locus["confidence"]["wilson95"][0] < 0.9 < locus["confidence"]["wilson95"][1]
    method["sha256"] = "Y"
    calibrate_joint(report, table)
    assert locus["confidence"] is None


def test_weak_frequency_signal_triggers_review_without_fraction():
    sites = [Variant(f"chr{i % 5 + 1}", 100 + i, "A", "C") for i in range(800)]
    af = np.linspace(0.2, 0.8, len(sites))
    normal, mixed = synthetic_counts(af, fraction=0.01)
    result = estimate_mixture(sites, af, normal, mixed)
    assert result["status"] == "trace_mixture" and result["fraction"] is None
    assert result["frequency_score"] >= 3


def test_reference_sensitive_pair_beyond_display_limit_is_visible():
    from flyby.console import summary
    from flyby.hla_ranking import Ranking

    ranking = Ranking(1)
    scores = np.zeros((3, 3))
    scores[0, 1], scores[0, 2] = 1.04, 1.0
    reads = np.zeros_like(scores)
    reads[0, 1], reads[0, 2] = 1000, 999
    passed = scores > 0
    words = np.zeros_like(scores)
    ranking.record(np.array(["a", "b", "c"]), scores, passed, reads, reads, words, words, passed, 1, 1000)
    row = ranking.finish({"a": "", "b": ""})
    assert row["gap"] == pytest.approx(0.04) and row["evidence_gap"] == pytest.approx(0.001)
    assert row["review_reasons"] == ["reference_sensitive"]
    text = summary("rank-hla", dict(assay="wes", platform="short", loci={"HLA-A": row}))
    assert "yes" in text and "sequence evidence alone" in text
