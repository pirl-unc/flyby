import gzip
import json
from itertools import pairwise
from pathlib import Path

import numpy as np
import pytest
import yaml

from flyby import profile_patient
from flyby.cli import main
from flyby.fingerprint import compare_fingerprints, fingerprint, load_panel
from flyby.models import Variant
from flyby.patient import _manifest

EXAMPLE = Path(__file__).resolve().parents[1] / "examples" / "patient.yaml"


def panel(path):
    with gzip.open(path, "wt") as out:
        out.write("##fileformat=VCFv4.2\n##contig=<ID=chr1,length=248956422>\n")
        out.write("#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n")
        for chrom in (1, 2, 3, 4, 5, 6, "X", "Y"):
            for j in range(40):
                out.write(f"{chrom}\t{j * 250000 + 1}\t.\tA\tG\t.\tPASS\tAF=0.5\n")
            out.write(f"{chrom}\t2\t.\tA\tG\t.\tPASS\tAF=0.5\n")
            out.write(f"{chrom}\t20000000\t.\tA\tG\t.\tPASS\tAF=0.01\n")
        out.write("2\t1\t.\tA\tT\t.\tPASS\tAF=0.5\n")


def test_panel_is_spaced_build_checked_and_independent_of_mhc(tmp_path):
    path = tmp_path / "sites.vcf.gz"
    panel(path)
    sites, af = load_panel(path, "GRCh38", 1000)
    assert len(sites) == 199 and (af == 0.5).all()
    assert {v.chrom for v in sites} == {f"chr{x}" for x in range(1, 6)}
    assert all((v.chrom, v.pos) != ("chr2", 1) for v in sites)
    assert all(a.chrom != b.chrom or b.pos - a.pos >= 250000 for a, b in pairwise(sites))
    assert load_panel(path, "GRCh38", 60)[0] == load_panel(path, "GRCh38", 60)[0]
    with pytest.raises(ValueError, match="build"):
        load_panel(path, "GRCh37", 200)
    with pytest.raises(ValueError, match="positive"):
        load_panel(path, "GRCh38", 0)


def test_likelihoods_allow_missing_alleles_and_block_cross_donor_matches():
    rng = np.random.default_rng(30)
    sites = [Variant(f"chr{i % 5 + 1}", 250000 * (i // 5) + 1, "A", "C") for i in range(300)]
    af = rng.uniform(0.2, 0.8, len(sites))
    parent, other, unrelated = rng.binomial(2, af, (3, len(sites)))

    def child():
        return rng.binomial(1, parent / 2) + rng.binomial(1, other / 2)

    donor = child()

    def counts(f):
        return np.column_stack((np.full(len(sites), 40), np.round(f * 40).astype(int)))

    left = counts(donor / 2)

    def compare(right, *, imbalance=False):
        return compare_fingerprints(sites, af, left, right, left_imbalance=False, right_imbalance=imbalance)

    assert compare(left)["status"] == "match"
    short = left.copy()
    short[99:] = 0
    assert compare(short)["flags"] == ["limited_overlap"]
    rna = counts(np.where(rng.random(len(sites)) < 0.2, rng.binomial(1, donor / 2), donor / 2))
    assert compare(rna, imbalance=True)["status"] == "match"
    assert compare(counts(unrelated / 2))["status"] == "conflict"
    for related in (parent, child()):
        report = compare(counts(related / 2))
        assert report["status"] == "review" and "relative_model_favored" in report["flags"]
    mixed = compare(counts(0.4 * donor + 0.1 * unrelated))
    assert mixed["status"] != "match" and "minor_allele_excess" in mixed["flags"]
    for vals in (np.zeros(len(sites)), np.ones(len(sites)) * 0.5):
        assert compare(counts(vals))["flags"] == ["low_genotype_diversity"]
    for sparse in (np.arange(300) >= 49, np.arange(300) % 5 >= 3):
        right = left.copy()
        right[sparse] = 0
        assert compare(right)["flags"] == ["low_overlap"]


def test_manifest_as_of_and_shared_material(tmp_path, monkeypatch):
    data = yaml.safe_load(EXAMPLE.read_text())
    data["runs"][-1]["available_day"] = 14
    data["normal_candidates"][0]["inherited_genotype"].append("N2")
    path = tmp_path / "patient.yaml"
    path.write_text(yaml.safe_dump(data))
    assert len(_manifest(path, 0)["runs"]) == 6
    assert len(_manifest(path, None)["runs"]) == 13
    assert len(_manifest(path, 42)["runs"]) == 10
    selected = _manifest(path, 14)
    assert selected["declared_normal_candidates"][0]["inherited_genotype"] == ["N1"]
    assert len(selected["visits"]) == 1
    (tmp_path / "example").mkdir()
    for run in selected["runs"].values():
        (tmp_path / run["path"]).touch()
    seen = []

    def collect(alignment, sites, build, ref, on_window=None, pool=None, pseudobulk=False):
        seen.append(alignment)
        return np.column_stack((np.full(len(sites), 40), np.arange(len(sites)) % 3 * 20))

    monkeypatch.setattr("flyby.patient.fingerprint", collect)
    vcf = tmp_path / "panel.vcf.gz"
    panel(vcf)
    dest = tmp_path / "sub" / "qc.json.gz"
    assert (
        main(["patient", "--manifest", str(path), "--sites-vcf", str(vcf), "--as-of-day", "14", "-o", str(dest)]) == 0
    )
    with gzip.open(dest, "rt") as stream:
        report = json.load(stream)
    assert len(set(seen)) == len(seen) == 7
    assert report["status_counts"] == {"match": 21}
    assert not report["review_required"]
    assert ".cram" not in json.dumps(report) and "R07" not in json.dumps(report)
    pairs = {(p["left"], p["right"]): p for p in report["pairs"]}
    assert pairs["R03", "R13"]["shared_material"] == "library"
    assert pairs["R03", "R04"]["shared_material"] == "extraction"
    assert pairs["R01", "R05"]["shared_material"] is None
    data["runs"][1]["path"] = data["runs"][0]["path"]
    path.write_text(yaml.safe_dump(data))
    with pytest.raises(ValueError, match="Repeated alignment"):
        profile_patient(path, vcf, as_of_day=0)


@pytest.mark.parametrize(
    "group,index,field,value,reason",
    [
        ("runs", 0, "id", "R02", "Duplicate"),
        ("runs", 0, "library", "L02", "Inconsistent library"),
        ("runs", 0, "build", "GRCh37", "one genome build"),
        ("visits", 0, "day", True, "integer day"),
        ("specimens", 0, "visit", "never", "Invalid visit"),
        ("normal_candidates", 0, "inherited_genotype", ["B0"], "Invalid normal"),
        ("normal_candidates", 0, "paired_depth_runs", ["R03"], "Invalid tumor DNA"),
    ],
)
def test_reject_bad_links(tmp_path, group, index, field, value, reason):
    data = yaml.safe_load(EXAMPLE.read_text())
    data[group][index][field] = value
    path = tmp_path / "case.yaml"
    path.write_text(yaml.safe_dump(data))
    with pytest.raises(ValueError, match=reason):
        _manifest(path, None)


def test_panel_pileup_excludes_other_bases_and_multiple_samples(tmp_path):
    pysam = pytest.importorskip("pysam")
    sites = [Variant("chr1", 1, "A", "G")]
    header = {"SQ": [{"SN": "1", "LN": 248956422}]}
    path = tmp_path / "input.bam"
    with pysam.AlignmentFile(str(path), "wb", header=header) as out:
        for i, base in enumerate("AGTC"):
            rec = pysam.AlignedSegment()
            rec.query_name = str(i)
            rec.query_sequence = base + "AAAA"
            rec.query_qualities = [35] * 5
            rec.reference_id = 0
            rec.reference_start = 0
            rec.cigarstring = "5M"
            rec.mapping_quality = 60
            out.write(rec)
    pysam.index(str(path))
    updates = []
    assert fingerprint(path, sites, "GRCh38", on_window=updates.append).tolist() == [[2, 1]]
    assert updates == [1]
    with pytest.raises(ValueError, match="build"):
        fingerprint(path, sites, "GRCh37")
    header["RG"] = [{"ID": "1", "SM": "N1"}, {"ID": "2", "SM": "N2"}]
    with pysam.AlignmentFile(str(path), "wb", header=header):
        pass
    with pytest.raises(ValueError, match="Multiple samples"):
        fingerprint(path, sites, "GRCh38")


def test_parallel_panel_preserves_marker_order_missing_observations_and_progress(tmp_path):
    from concurrent.futures import ProcessPoolExecutor
    from multiprocessing import get_context

    pysam = pytest.importorskip("pysam")
    path = tmp_path / "counts.bam"
    header = {"SQ": [{"SN": "1", "LN": 248956422}]}
    sites = [Variant("chr1", 1 + i * 250000, "A", "C") for i in range(97)]
    with pysam.AlignmentFile(str(path), "wb", header=header) as out:
        for i, v in enumerate(sites):
            for j in range(i % 11):
                read = pysam.AlignedSegment()
                read.query_name = f"{i}-{j}"
                read.query_sequence = "CA" if j % 2 else "AA"
                read.query_qualities = [35] * 2
                read.reference_id = 0
                read.reference_start = v.pos - 1
                read.cigarstring = "2M"
                read.mapping_quality = 60
                out.write(read)
    pysam.index(str(path))
    sites.append(Variant("chr2", 1, "A", "C"))
    sites.reverse()
    expected = fingerprint(path, sites, "GRCh38")
    updates = []
    with ProcessPoolExecutor(2, mp_context=get_context("spawn")) as pool:
        result = fingerprint(path, sites, "GRCh38", on_window=updates.append, pool=pool)
    np.testing.assert_array_equal(expected, result)
    assert updates[-1] == len(sites) and len(updates) >= 3
    assert all(a < b for a, b in pairwise(updates))
    assert result[0].tolist() == [0, 0] and result[1].tolist() == [8, 4]


def test_many_library_scores_reuse_likelihoods_without_changing_pair_specific_evidence(monkeypatch):
    from itertools import combinations

    from flyby import fingerprint as module

    rng = np.random.default_rng(34)
    sites = [Variant(f"chr{i % 5 + 1}", 1 + i * 250000, "A", "C") for i in range(513)]
    af = rng.uniform(0.2, 0.8, len(sites))
    geno = rng.binomial(2, af) / 2
    evidence = {}
    imbalance = {}
    for i in range(9):
        depth = rng.integers(0, 60 if i else 9, len(sites))
        alt = rng.binomial(depth, geno if i % 3 else 1 - geno)
        evidence[i] = np.column_stack((depth, alt))
        imbalance[i] = bool(i % 2)
    expected = [
        (
            a,
            b,
            compare_fingerprints(
                sites, af, evidence[a], evidence[b], left_imbalance=imbalance[a], right_imbalance=imbalance[b]
            ),
        )
        for a, b in combinations(evidence, 2)
    ]
    calls = []
    original = module._likelihoods

    def prepare(*args):
        calls.append(1)
        return original(*args)

    monkeypatch.setattr(module, "_likelihoods", prepare)
    with np.errstate(all="raise"):
        assert list(module.compare_panel(sites, af, evidence, imbalance)) == expected
    assert len(calls) == len(evidence)


@pytest.mark.parametrize("workers", [0, -1, 1.5, True])
def test_invalid_reader_count_is_rejected_before_io(workers):
    with pytest.raises(ValueError, match="workers"):
        profile_patient("absent", "absent", workers=workers)
