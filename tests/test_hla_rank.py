import json
import random
from pathlib import Path

import numpy as np
import pytest

from benchmarks.hla_validation import fit, rows, score
from flyby import rank_hla
from flyby.cli import main
from flyby.hla_rank import calibrate, stratum
from flyby.hla_ranking import Ranking
from flyby.hla_typing import infer_hla_candidates


def test_rank_keeps_exact_ties_and_collapses_synonyms():
    rng = random.Random(473)
    template = "".join(rng.choices("ACGT", k=2000))
    refs = {}
    for name, x, y in [("01:01:01", "A", "G"), ("02:01", "G", "T"), ("03:01", "A", "T"), ("11:01", "G", "G")]:
        refs["HLA-B*" + name] = template[:445] + x + template[446:1218] + y + template[1219:]
    a, b, *_ = refs.values()
    refs["HLA-B*01:01:02"] = a
    reads = [r for s in (a, b) for r in (s[:1000], s[1000:])] * 40
    ranking = Ranking(25)
    calls = infer_hla_candidates(reads, refs, wes=True, ranking=ranking)
    result = ranking.finish(calls)
    assert not calls
    assert result["status"] == "tied" and result["gap"] == 0
    assert result["top_ties"] == 2 and result["evidence_tie"]
    assert stratum(result) is None
    assert len({tuple(v["alleles"]) for v in result["alternatives"]}) == result["eligible_sets"]
    linked = Ranking(1)
    resolved = infer_hla_candidates([a, b] * 40, refs, wes=True, ranking=linked)
    assert resolved == infer_hla_candidates([a, b] * 40, refs, wes=True)
    assert linked.finish(resolved)["status"] == "pair"
    assert len(linked.report["alternatives"]) == 1 and linked.report["eligible_sets"] > 1
    assert linked.report["gap"] > 0


def test_reports_screened_alternatives_and_retains_best_eligible_template():
    ranking = Ranking(25)
    names = np.array(["a", "a", "b", "c"])
    scores = np.diag([1.0, 0.99, 0.5, 0.3])
    scores[0, 2] = 1.5
    scores[1, 2] = 1.2
    scores[2, 3] = 1.1
    valid = np.eye(4, dtype=bool)
    valid[1, 2] = True
    data = np.full((4, 4), 25.0)
    ranking.record(names, scores, valid, data, data, data, data, valid, 40, 10)
    assert ranking.report["alternatives"][0]["score"] == 1.2
    assert ranking.report["screened"][0]["reason"] == "support"
    assert ranking.report["screened"][0]["alleles"] == ["b", "c"]
    assert ranking.report["eligible_sets"] == 4
    assert ranking.report["evidence_tie"]


def test_cli_sparse_reports_and_calibration_guards(tmp_path, monkeypatch, capsys):
    fasta = tmp_path / "test.fa"
    fasta.write_text("".join(f">HLA-{g}*01:01\n" + "AGTC" * 400 + "\n" for g in "ABC"))
    monkeypatch.setattr("flyby.hla_rank.iter_bam_region_sequences", lambda *a, **kw: iter(()))
    assert (
        main(["rank-hla", "--bam", "input.bam", "--assay", "wes", "--platform", "short", "--hla-fasta", str(fasta)])
        == 0
    )
    r = json.loads(capsys.readouterr().out)
    assert all(x["status"] == "insufficient" and x["confidence"] is None for x in r["loci"].values())
    with pytest.raises(ValueError, match="short-read exomes"):
        rank_hla("a", assay="rna", platform="short", rescue=True)
    with pytest.raises(ValueError, match="Calibration"):
        calibrate(r, {"schema": "flyby-reliability-v1", "method": {}})
    with pytest.raises(ValueError, match="25"):
        Ranking(0)


def test_calibration_reports_counts_and_omits_unsupported_strata():
    genes = ("HLA-A", "HLA-B", "HLA-C")
    report = dict(
        assay="wes",
        platform="short",
        seconds=1,
        method={"model": "test"},
        loci={g: dict(status="pair", evidence_tie=False, gap=0.1, confidence=None, calls=["a", "b"]) for g in genes},
    )
    report["loci"]["HLA-B"].update(evidence_tie=True)
    expected = {genes[0]: {"a", "b"}, genes[1]: {"a", "b"}, genes[2]: {"c", "b"}}
    table = fit([(report, expected)] * 5)
    assert table["bins"]["separated"] == dict(total=10, correct=5)
    result = score([(report, expected)], {"b": "I"}, table)
    assert result["brier"]["model"] == 0.25
    assert result["ciwd_I"]["matched"] == 3
    assert report["loci"]["HLA-B"]["confidence"] is None
    assert report["loci"]["HLA-A"]["confidence"]["estimated_exact"] == 0.5
    for k, v in [("method", {"model": "other"}), ("platform", "ont"), ("assay", "rna")]:
        with pytest.raises(ValueError, match="Calibration"):
            calibrate(dict(report, **{k: v}), table)
    table["bins"]["separated"]["correct"] = 11
    with pytest.raises(ValueError, match="counts"):
        calibrate(report, table)


def test_validation_is_family_separated_and_independent_of_previous_donors():
    records = rows()
    assert len({r["family"] for r in records if r["split"] == "calibration"}) == 20
    assert len({r["family"] for r in records if r["split"] == "evaluation"}) == 20
    previous = "".join(
        (Path("benchmarks") / f).read_text() for f in ("geuvadis.tsv", "hla_assays.tsv", "hla_exomes.tsv")
    )
    assert all(r["donor"] not in previous for r in records)
