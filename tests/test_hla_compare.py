"""Matching and failure semantics for the independent class I benchmark."""

import csv
from pathlib import Path

import pytest

from benchmarks.hla_compare import cohort, evaluate, metrics, parse_calls, write_fastq


def test_reserved_exomes_do_not_overlap_other_manifests():
    evaluation, challenge = cohort("evaluation", "wes"), cohort("challenge", "wes")
    assert (len(evaluation), len(challenge)) == (32, 5)
    rows = evaluation + challenge
    assert len({r["family"] for r in rows}) == len(rows)
    prior = {r["donor"] for r in cohort("matched", "wes")}
    with (Path(__file__).resolve().parents[1] / "benchmarks/geuvadis.tsv").open() as f:
        prior.update(r["file"].split(".")[0] for r in csv.DictReader(f, delimiter="\t"))
    for r in rows:
        assert r["donor"] not in prior
        assert int(r["mapped"]) > 0 and r["source"].startswith("phase3/data/" + r["donor"] + "/exome_alignment/")
    with pytest.raises(ValueError):
        cohort("evaluation", "rna")


def test_t1k_preserves_ambiguity_and_ignores_filtered_and_secondary_guesses(tmp_path):
    path = tmp_path / "result.tsv"
    path.write_text(
        "HLA-A\t2\tHLA-A*01:01:01,HLA-A*01:01:02\t20\t23\tHLA-A*02:01,HLA-A*03:01\t11\t5\n"
        "HLA-B\t2\tHLA-B*08:01\t27\t0\t.\t0\t-1\tHLA-B*40:02;10;5\n"
    )
    calls = parse_calls("t1k", path)
    stats = metrics(calls["HLA-A"], {"HLA-A*01:01", "HLA-A*02:01"})
    assert stats["ambiguous"] == stats["matched"] == stats["compatible"] == stats["called"] == 1
    assert stats["exact"] == 0 and calls["HLA-B"] == []


def test_optitype_counts_distinct_calls_and_retains_missing_donors(tmp_path):
    path = tmp_path / "a-wes.tsv"
    path.write_text("\tA1\tA2\tB1\tB2\tC1\tC2\tReads\n0\tA*01:01\tA*01:01\tB*07:02\tB*08:01\tC*07:01\tC*07:02\t200\n")
    truth = {"HLA-A": {"HLA-A*01:01"}, "HLA-B": {"HLA-B*07:02", "HLA-B*08:01"}, "HLA-C": {"HLA-C*07:01", "HLA-C*07:02"}}
    rows = [dict(donor=d, assay="wes") for d in "ab"]
    result = evaluate(rows, {"a": truth, "b": truth}, tmp_path, "optitype")["all"]
    assert result["called"] == result["matched"] == 5
    assert result["expected"] == 10 and result["failures"] == 1 and result["complete"] == 1
    assert result["empty"] == result["exact"] == 3
    path.write_text(path.read_text().replace("B*08:01", "A*02:01"))
    with pytest.raises(ValueError, match="Unexpected"):
        parse_calls("optitype", path)


def test_extract_primary_reads_with_forward_qualities(tmp_path):
    pysam = pytest.importorskip("pysam")
    path = tmp_path / "slice.bam"
    with pysam.AlignmentFile(path, "wb", header={"SQ": [{"SN": "6", "LN": 100}]}) as out:
        for flag in [16, 256, 512, 1024, 2048]:
            read = pysam.AlignedSegment()
            read.query_name = "test"
            read.flag = flag
            read.reference_id = 0
            read.reference_start = 4
            read.cigarstring = "4M"
            read.query_sequence = "CATT"
            read.query_qualities = pysam.qualitystring_to_array("ABCD")
            out.write(read)
    fq = tmp_path / "reads.fq"
    assert write_fastq(path, fq) == 1
    assert fq.read_text() == "@r1\nAATG\n+\nDCBA\n"
