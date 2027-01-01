import json
from collections import Counter
from pathlib import Path

import numpy as np
import pytest
import yaml

from flyby import profile_patient
from flyby.cli import main
from flyby.hla_joint import _combine, _decide, _representatives
from flyby.hla_pairs import FragmentEvidence
from flyby.hla_rank import GENES


def run(key, role="normal", assay="WGS"):
    return dict(id=key, specimen=key, assay=assay, role=role, covered_sites=120, extraction=key)


def locus(lead, other="", *, gap=0.1, status="pair"):
    alternatives = [dict(alleles=list(lead), score=1.0, evidence_score=1.0)]
    if other:
        alternatives.append(dict(alleles=list(other), score=1.0 - gap, evidence_score=1.0 - gap))
    calls = sorted(set(lead) & set(other)) if status == "tied" else list(lead)
    return dict(
        status=status, calls=calls, alternatives=alternatives, screened=[], gap=gap, evidence_tie=status == "tied"
    )


def test_joint_refinement_and_removing_each_source():
    runs = dict(n=run("n"), d=run("d", "tumor"), r=run("r", "tumor", "RNA"))
    loci = dict(n=locus("ab", "ac", gap=0.004), d=locus("ac"), r=locus("ac"))
    result = _combine(runs, {k: dict(loci=dict.fromkeys(GENES, v)) for k, v in loci.items()})
    decision = result["loci"]["HLA-B"]
    assert decision["status"] == "refined"
    assert decision["calls"] == ["a", "c"] and decision["normal_calls"] == ["a", "b"]
    assert decision["leave_one_out"]["n"]["status"] == "no_normal_evidence"
    assert decision["leave_one_out"]["r"]["status"] == "unresolved"
    assert decision["alternatives"][0]["leading_runs"] == ["d", "r"]
    assert not result["review_loci"]
    # One allele in tumor DNA and RNA can reflect loss or expression imbalance.
    loci.update(d=locus("a", status="single"), r=locus("a", status="single"))
    withheld = _decide(runs, loci)
    assert withheld["status"] == "unresolved" and not withheld["calls"]
    assert withheld["normal_calls"] == ["a", "b"]


def test_strong_disagreements_and_absent_normal_block_refinement():
    runs = dict(a=run("a"), b=run("b"), r=run("r", "tumor", "RNA"))
    loci = dict(a=locus("ab"), b=locus("bc"), r=locus("bc"))
    result = _decide(runs, loci)
    assert result["status"] == "normal_conflict" and not result["calls"]
    assert _decide({"r": runs["r"]}, loci)["status"] == "no_normal_evidence"
    loci["a"] = locus("ab", "bc", gap=0, status="tied")
    assert _decide(runs, loci)["calls"] == ["b", "c"]
    loci["a"] = locus("a", status="single")
    assert _decide(runs, loci)["status"] == "unresolved"


def test_repeat_runs_and_libraries_do_not_multiply_support():
    runs = dict(a=run("a"), b=run("b", "tumor"), c=run("c", "tumor", "WES"), d=run("d", "tumor"))
    runs["c"].update(extraction="b", specimen="b")
    runs["d"].update(specimen="b")
    assert set(_representatives(runs)) == {"a", "b"}
    assert set(_representatives(dict(reversed(runs.items())))) == {"a", "b"}


@pytest.mark.parametrize("mismatch", [True, False])
@pytest.mark.parametrize("mode", [[], ["shared"]])
def test_patient_typing_obeys_qc_and_temporal_cutoff(tmp_path, monkeypatch, capsys, mismatch, mode):
    example = Path(__file__).resolve().parents[1] / "examples" / "patient.yaml"
    data = yaml.safe_load(example.read_text())
    data["runs"] = [*data["runs"][:3], data["runs"][6]]
    data.pop("normal_candidates")
    data["runs"][2]["available_day"] = 7
    path = tmp_path / "patient.yaml"
    path.write_text(yaml.safe_dump(data))
    (tmp_path / "example").mkdir()
    for rec in data["runs"][:2]:
        (tmp_path / rec["path"]).touch()
    rng = np.random.default_rng(800)
    base = rng.binomial(2, 0.5, 200)
    unrelated = rng.binomial(2, 0.5, 200)
    vcf = tmp_path / "panel.vcf"
    with vcf.open("w") as out:
        out.write("#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n")
        for i in range(200):
            out.write(f"{1 + i % 5}\t{1 + 250000 * (i // 5)}\t.\tA\tT\t.\tPASS\tAF=0.5\n")

    def counts(bam, *args):
        genotype = unrelated if mismatch and bam.name == "R02.cram" else base
        return np.column_stack((np.full(200, 40), genotype * 20))

    seen = []

    def rank(bam, **kwargs):
        seen.append(bam.name)
        if mode:
            words = tuple(np.arange(i, i + 8, dtype=np.int32) for i in (0, 8))
            data = FragmentEvidence(
                words, np.array(["a", "b"]), np.zeros(2), np.full(16, 10), Counter({w.tobytes(): 10 for w in words})
            )
            kwargs["_evidence"].update(dict.fromkeys(GENES, data))
        return dict(loci={gene: locus("ab") for gene in GENES})

    monkeypatch.setattr("flyby.patient.fingerprint", counts)
    monkeypatch.setattr("flyby.hla_joint.rank_hla", rank)
    assert (
        main(["patient", "--manifest", str(path), "--sites-vcf", str(vcf), "--joint-hla", *mode, "--as-of-day", "0"])
        == 0
    )
    report = json.loads(capsys.readouterr().out)
    result = report["joint_hla"]
    if mismatch:
        assert result["status"] == "blocked_identity" and not seen and not result["loci"]
    else:
        assert seen == ["R01.cram", "R02.cram"]
        if mode:
            assert result["model"] == "flyby-shared-v2"
            assert result["loci"]["HLA-B"]["status"] == "supported"
            result = result["consensus"]
        assert result["loci"]["HLA-B"]["status"] == "corroborated"
    assert "joint_hla" not in profile_patient(path, vcf, as_of_day=0)


def test_singleton_requires_second_allele_evidence_in_normal_and_two_assays():
    runs = dict(a=run("a"), b=run("b", "normal", "WES"), r=run("r", "tumor", "RNA"))
    loci = dict(a=locus("a", status="single"), b=locus("ab"), r=locus("ab"))
    assert _decide(runs, loci)["status"] == "unresolved"
    loci["a"]["screened"] = [dict(alleles=["a", "b"], reciprocal_gain=4)]
    assert _decide(runs, loci)["calls"] == ["a", "b"]
    runs["r"].update(assay="WES")
    assert _decide(runs, loci)["status"] == "unresolved"


def test_template_categories_for_rare_stress_test():
    import random

    from benchmarks.hla_rare import sample_pairs

    genes = {"HLA-B*08:01": "G" * 3000, "HLA-B*35:01": "A" * 3000, "HLA-B*44:01": "C" * 3000}
    labels = dict(zip(genes, ("I", "R", "C"), strict=True))
    assert list(sample_pairs(genes, genes, labels, 1, random.Random(2))) == [("HLA-B*35:01", "HLA-B*44:01")]
