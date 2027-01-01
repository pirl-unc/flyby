"""Offline controls for the independent GEUVADIS comparison."""

from collections import Counter

from benchmarks.donors import common_panel, resolved_pair, score
from flyby.hla import encode_kmers_2bit
from flyby.hla_typing import _observations, load_hla_panel


def test_two_field_truth_and_no_call_denominator():
    assert resolved_pair("HLA-B", ["07:02:01/07:02:02", "07:02"]) == {"HLA-B*07:02"}
    for bad in ["07:02/07:03", "07:02N", "NA", "", "07"]:
        assert resolved_pair("HLA-B", [bad, "07:02"]) is None
    expected = {"HLA-A": {"HLA-A*01:01"}, "HLA-B": {"HLA-B*07:02", "HLA-B*40:02"}, "HLA-C": {"HLA-C*01:02"}}
    stats = dict(score(["HLA-A*01:01", "HLA-A*02:01", "HLA-B*40:02"], expected))
    assert stats["HLA-A"]["matched"] == 1 and stats["HLA-A"]["exact_sets"] == 0
    assert stats["HLA-B"]["partial"] == 1
    assert stats["HLA-C"]["no_calls"] == 1 and stats["HLA-C"]["expected"] == 1


def test_panel_retains_synonymous_templates_and_uses_total_only(tmp_path):
    src = tmp_path / "all.fa"
    src.write_text(">B*08:01:01\nACCT\n>B*08:01:04\nACCC\n>B*08:02\nCCTA\n")
    catalog = tmp_path / "catalog.csv"
    catalog.write_text("ALLELE,TOTAL,EURO\nB*08:01,C,I\nB*08:02,I,C\nB*08:02:01G,C,C\n")
    dest = tmp_path / "common.fa"
    common_panel(src, catalog, dest)
    assert set(load_hla_panel(dest).values()) == {"ACCT", "ACCC"}


def test_batched_word_counts_preserve_per_read_multiplicity_and_spans():
    a, b = "ACCT" * 20, "TGAC" * 20
    reads = [a, b] * 2049 + [a] * 26000 + [b, "N" * 99, a.lower()]
    keys = set(encode_kmers_2bit(a + b, 21))
    counts, spans = _observations(iter(reads), keys, 21)
    expected = Counter()
    for seq, n in Counter(reads).items():
        expected.update(dict.fromkeys(keys.intersection(encode_kmers_2bit(seq, 21)), n))
    assert counts == expected and spans == [a[:75], b[:75]] * 2048


def test_selection_uses_one_library_per_donor_before_splitting():
    import io

    from benchmarks.donors import cohort

    manifest = ["Files"]
    truth = []
    for group, offset in (("CEPH", 10000), ("YRI", 20000)):
        for i in reversed(range(17)):
            donor = f"NA{offset + i}"
            manifest.extend(f"E-GEUV-1/processed/{donor}.{lib}.bam" for lib in ("z", "a"))
            truth.append(f"{donor} {group} 01:01 02:01 08:01 40:02 07:01 07:01")
    rows = cohort(io.StringIO("\n".join(manifest)), io.StringIO("\n".join(truth)))
    assert len(rows) == 32 and len({r[2] for r in rows}) == 32
    assert all(row[3].endswith(".a.bam") for row in rows)
    assert [row[2] for row in rows if row[0] >= 4][:2] == ["NA10004", "NA20004"]


def test_read_batching_retains_class_ii_and_ambiguous_loci():
    import random

    from flyby.hla_typing import infer_hla_candidates

    rng = random.Random(2)
    a, b = ("".join(rng.choices("ACGT", k=120)) for _ in range(2))
    refs = {"HLA-DRB1*01:01": a, "HLA-DRB1*03:01": b, "HLA-DRB1*04:01": b}
    assert infer_hla_candidates([a, b] * 5000, refs) == {"HLA-DRB1*01:01": a}


def test_challenge_excludes_partial_and_multi_template_families():
    import random

    from benchmarks.hla_challenge import challenge

    refs = {
        "HLA-B*08:01:01": "ACGT" * 200,
        "HLA-B*08:01:04": "TGCA" * 200,
        "HLA-B*40:02": "GCTA" * 200,
        "HLA-B*15:01": "ATCG" * 200,
        "HLA-B*27:05": "ACGT" * 100,
    }
    [(reads, other, control)] = challenge(refs, {"HLA-B*40:02"}, random.Random(4), 1)
    assert (other, control) == ("HLA-B*15:01", "HLA-B*40:02")
    assert len(reads) == 2800 and all(len(read) == 100 for read in reads)
