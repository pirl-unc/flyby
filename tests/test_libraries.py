"""Compact longitudinal inputs and molecule-level RNA evidence."""

import json
import random

import pytest
import yaml

from flyby.cli import main
from flyby.hla import hla_region
from flyby.hla_joint import _representatives, _source
from flyby.libraries import assay_name, technology
from flyby.models import Variant
from flyby.patient import _manifest, profile_patient
from flyby.reads import pileup_counts


@pytest.mark.parametrize("assay", ["WGS", "WES", "rna-seq", "scRNA-seq"])
@pytest.mark.parametrize(
    "platform,model", [("ILMN", "short"), ("ONT-direct", "ont"), ("PacBio-HiFi", "hifi"), ("PacBio-Kinnex", "other")]
)
def test_library_labels(assay, platform, model):
    assert technology(platform, strict=True) == model
    run = dict(assay=assay_name(assay), role="normal")
    assert _source(run) == ("normal" if assay in ("WGS", "WES") else "rna")


def test_technology_and_technical_repeats():
    assert technology("PacBio") == "other" and technology("PacBio CCS") == "hifi"
    with pytest.raises(ValueError, match="technologies"):
        technology("Illumina+ONT")
    with pytest.raises(ValueError, match="assay"):
        assay_name("scDNA")
    runs = {
        k: dict(specimen="t", assay=assay, role="tumor", platform=tech, covered_sites=100, extraction=extraction)
        for k, assay, tech, extraction in [
            ("a", "RNA", "ILMN", "a"),
            ("b", "RNA", "ONT", "b"),
            ("c", "scRNA", "ILMN", "c"),
            ("d", "RNA", "HiFi", "a"),
            ("e", "RNA", "Illumina", "e"),
        ]
    }
    assert set(_representatives(runs, shared=True)) == {"a", "b", "c"}
    assert set(_representatives(runs)) == {"a"}
    for run in runs.values():
        del run["extraction"]
    assert set(_representatives(runs, shared=True)) == {"a", "c"}


def _record(pysam, out, index, pos, seq, name, cell=None, umi=None, flag=0):
    read = pysam.AlignedSegment()
    read.query_name = name
    read.query_sequence = seq
    read.query_qualities = [35] * len(seq)
    read.flag = flag
    read.reference_id = index
    read.reference_start = pos - 1
    read.cigarstring = f"{len(seq)}M"
    read.mapping_quality = 60
    if cell is not None:
        read.set_tag("CB", cell)
    if umi is not None:
        read.set_tag("UB", umi)
    out.write(read)


def test_pseudobulk_uses_one_strict_vote_per_cell_and_umi(tmp_path):
    pysam = pytest.importorskip("pysam")
    bam = tmp_path / "test.bam"
    with pysam.AlignmentFile(str(bam), "wb", header={"SQ": [{"SN": "1", "LN": 1000}]}) as out:
        for i, (cell, umi, seq) in enumerate(
            [
                ("a", "x", "GGGGGA"),
                ("b", "x", "AA"),
                ("a", "z", "GA"),
                ("a", "q", "TCG"),
                ("c", "x", "CGC"),
                (None, "x", "GG"),
                ("c", None, "GG"),
                ("c", "-", "GG"),
            ]
        ):
            for j, base in enumerate(seq):
                _record(pysam, out, 0, 1, base + "A", f"{i}-{j}", cell, umi)
    pysam.index(str(bam))
    sites = [Variant("chr1", 1, "A", "G")]
    result = pileup_counts(bam, sites, pseudobulk=True, biallelic_only=True)
    assert result == {"bulk": {sites[0].mutation_id: (2, 1)}}
    with pytest.raises(ValueError, match="Pseudobulk"):
        pileup_counts(bam, sites, pseudobulk=True, by_cell=True)


def test_scrna_hla_duplicate_reads_do_not_create_new_molecules(tmp_path, capsys):
    pysam = pytest.importorskip("pysam")
    bam = tmp_path / "reads.bam"
    fasta = tmp_path / "hla.fa"
    rng = random.Random(35)
    a, b = ("".join(rng.choices("ACTG", k=1000)) for _ in range(2))
    fasta.write_text("".join(f">HLA-{g}*01:01\n{a}\n>HLA-{g}*02:01\n{b}\n" for g in "ABC"))
    pos = int(hla_region("HLA-B", "GRCh38").split(":")[1].split("-")[0]) + 100
    with pysam.AlignmentFile(str(bam), "wb", header={"SQ": [{"SN": "chr6", "LN": 170805979}]}) as out:
        for i in range(40):
            _record(pysam, out, 0, pos, a, f"ra{i}", "secret-a", f"u{i}")
            _record(pysam, out, 0, pos, b, f"rb{i}", "secret-b", f"u{i}")
            _record(pysam, out, 0, pos, b[:100], f"dupe{i}", "secret-a", f"u{i}")
        _record(pysam, out, 0, pos, a, "untagged")
        _record(pysam, out, 0, pos, a, "secondary", "secret-a", "unused", flag=256)
    pysam.index(str(bam))
    assert (
        main(
            [
                "rank-hla",
                "--bam",
                str(bam),
                "--assay",
                "scRNA",
                "--platform",
                "PacBio-HiFi",
                "--hla-fasta",
                str(fasta),
                "--no-progress",
            ]
        )
        == 0
    )
    raw = capsys.readouterr().out
    assert "secret" not in raw
    rank = json.loads(raw)
    assert rank["assay"] == "scrna" and rank["platform"] == "hifi"
    assert rank["loci"]["HLA-A"]["status"] == "insufficient"
    row = rank["loci"]["HLA-B"]
    assert row["molecule_counts"] == dict(alignments=121, tagged=120, molecules=80)
    assert row["calls"] == ["HLA-B*01:01", "HLA-B*02:01"]


def test_compact_patient_tracks_tagged_molecules_and_excludes_future_files(tmp_path):
    pysam = pytest.importorskip("pysam")
    case = tmp_path / "case.yaml"
    data = dict(
        patient_id="test",
        build="GRCh38",
        samples=[
            dict(id="N", role="normal", runs=[dict(id="n", assay="WGS", platform="ILMN", path="n.bam")]),
            dict(
                id="T",
                role="tumor",
                runs=[
                    dict(id="t", assay="WES", platform="PacBio-HiFi", path="t.bam", somatic_vcf="sites.vcf"),
                    dict(id="r", assay="scRNA", platform="ONT", path="r.bam"),
                ],
            ),
            dict(id="T2", role="tumor", day=42, runs=[dict(id="later", assay="RNA", platform="Kinnex", path="absent")]),
        ],
    )
    case.write_text(yaml.safe_dump(data))
    panel = tmp_path / "panel.vcf"
    header = "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n"
    sites = [(c, 1 + 250000 * j) for c in range(1, 6) for j in range(30)]
    panel.write_text(header + "".join(f"{c}\t{p}\t.\tA\tC\t.\tPASS\tAF=0.5\n" for c, p in sites))
    (tmp_path / "sites.vcf").write_text(header + "1\t1\t.\tA\tC\t.\tPASS\t.\n")
    for name in ("n", "t", "r"):
        path = tmp_path / f"{name}.bam"
        with pysam.AlignmentFile(
            str(path), "wb", header={"SQ": [{"SN": str(c), "LN": 10000000} for c in range(1, 6)]}
        ) as out:
            for i, (c, pos) in enumerate(sites):
                for j in range(20):
                    alt = j < 10 * (i % 3)
                    for k in range(3 if name == "r" else 1):
                        _record(pysam, out, c - 1, pos, "CA" if alt else "AA", f"{i}-{j}-{k}", "secret", str(j))
        pysam.index(str(path))
    report = profile_patient(case, panel, as_of_day=0, workers=2, track_somatic=True)
    assert report["status_counts"] == {"match": 3}
    assert "later" not in json.dumps(report) and "secret" not in json.dumps(report)
    assert all(not pair["mixtures"] for pair in report["pairs"] if "r" in (pair["left"], pair["right"]))
    assert report["runs"][-1]["count_unit"] == "cell_umi"
    assert report["somatic"]["markers"][0]["runs"]["r"]["depth"] == 20
    assert len(report["somatic"]["normal_checks"]) == 1
    assert len(_manifest(case, 42)["visits"]) == 2
    data["samples"][1]["runs"][-1]["somatic_vcf"] = "forbidden.vcf"
    case.write_text(yaml.safe_dump(data))
    with pytest.raises(ValueError, match="tumor DNA"):
        _manifest(case, 0)
    data["samples"][1]["runs"][-1]["availble_day"] = 3
    case.write_text(yaml.safe_dump(data))
    with pytest.raises(ValueError, match="availble_day"):
        _manifest(case, 0)


def test_documented_case_keeps_day_and_library_availability_separate():
    from pathlib import Path

    example = Path("examples/case.yaml")
    assert set(_manifest(example, 0)["runs"]) == {"normal", "exome", "bulk", "cells"}
    assert "genome" in _manifest(example, 120)["runs"]
    assert "direct" not in _manifest(example, 123)["runs"]
    assert "direct" in _manifest(example, 124)["runs"]
