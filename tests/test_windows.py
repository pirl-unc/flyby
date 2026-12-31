"""Controls for batched depth and GC normalization."""

from types import SimpleNamespace

import numpy as np
import pytest

from flyby.cn import gc_normalize_log2_ratios, profile_cn, segment_chromosome_bins
from flyby.models import DepthBin
from flyby.reads import _target_depth, alignment_depth


def test_sparse_windows_share_seeks_but_preserve_nested_intervals():
    seeks = []

    def fetch(name, start, end):
        seeks.append((start, end))
        for left, right in [(5, 15), (20, 30), (200000, 200001)]:
            yield SimpleNamespace(
                reference_start=left,
                reference_end=right,
                flag=0,
                mapping_quality=60,
                get_overlap=lambda a, b, x=left, y=right: max(0, min(b, y) - max(a, x)),
            )

    result = list(
        _target_depth(SimpleNamespace(fetch=fetch), "1", [(25, 30), (0, 100), (10, 12), (5, 10), (200000, 200002)])
    )
    assert seeks == [(0, 100), (200000, 200002)]
    assert result == [(0, 100, 0.2), (5, 10, 1), (10, 12, 1), (25, 30, 1), (200000, 200002, 0.5)]


def test_target_depth_handles_gaps_and_duplicates(tmp_path):
    pysam = pytest.importorskip("pysam")
    path = str(tmp_path / "reads.bam")
    with pysam.AlignmentFile(path, "wb", header={"SQ": [{"SN": "1", "LN": 100}]}) as handle:
        for flag in (0, 1024):
            read = pysam.AlignedSegment()
            read.query_name = str(flag)
            read.query_sequence = "A" * 10
            read.flag = flag
            read.reference_id = 0
            read.reference_start = 5
            read.cigarstring = "5M10N5M"
            read.mapping_quality = 45
            handle.write(read)
    pysam.index(path)
    bed = tmp_path / "targets.bed"
    bed.write_text("1 20 30\n1 0 10\n1 10 20\n1 0 10\n")
    assert list(alignment_depth(path, targets=bed).values()) == [0.5, 0.5, 0.0]
    bed.write_text("1 99 101\n")
    with pytest.raises(ValueError, match="Invalid"):
        alignment_depth(path, targets=bed)


def test_cn_missing_gc_zero_tumor_and_invalid_grid():
    bins = [DepthBin("1", i, i + 1, 10, 10, gc_fraction=0.4) for i in range(12)]
    bins.extend([DepthBin("2", 0, 1, 0, 10), DepthBin("X", 0, 1, 5, 10), DepthBin("Y", 0, 1, 20, 0)])
    np.testing.assert_allclose(gc_normalize_log2_ratios(bins), [0] * 12 + [-4, -1, 0])
    with pytest.raises(ValueError, match="ploidy"):
        profile_cn(bins, ploidy_grid_points=1)
    with pytest.raises(ValueError, match="nonnegative"):
        profile_cn(bins, segmentation_penalty=np.nan)
    with pytest.raises(ValueError, match="one log2 ratio"):
        segment_chromosome_bins(bins, [1])


@pytest.mark.parametrize("max_sites", [1, 20000])
def test_germline_repeats_and_split_alleles_cannot_fake_baf(tmp_path, monkeypatch, max_sites):
    from flyby import reads

    sites = tmp_path / "germline.vcf"
    sites.write_text(
        "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n"
        + "1\t10\t.\tA\tG\t.\tPASS\t.\n" * 3
        + "1\t20\t.\tA\tC\t.\tPASS\t.\nchr1\t20\t.\tA\tG\t.\tPASS\t.\n"
    )

    def counts(path, variants, **kwargs):
        assert [v.pos for v in variants] == [10]
        return {"bulk": {v.mutation_id: (30, 15) for v in variants}}

    monkeypatch.setattr(reads, "pileup_counts", counts)
    bins, stats = reads.germline_evidence(
        [DepthBin("1", 0, 100, 30.0, 30.0)], sites, "normal", "tumor", max_sites=max_sites
    )
    assert stats["n_hets"] == 1
    assert bins[0].minor_baf is None


def test_site_windows_follow_requests_across_10kb_boundaries():
    from flyby import Variant
    from flyby.reads import _pileup_windows

    sites = [Variant("1", pos, "C", "T") for pos in (9999, 10001, 19998, 19999, 5000000)]
    sites.extend((Variant("1", 10001, "C", "A"), Variant("X", 1, "C", "T")))
    groups = list(_pileup_windows(list(reversed(sites))))
    assert [(chrom, list(group)) for chrom, group in groups] == [
        ("chr1", [9998, 10000, 19997]),
        ("chr1", [19998]),
        ("chr1", [4999999]),
        ("chrX", [0]),
    ]
    assert [v.alt for v in groups[0][1][10000]] == ["A", "T"]
    assert not list(_pileup_windows([]))


def test_grouping_retains_aliases_gc_order_and_distinct_par_blocks():
    from flyby.cn import _segmentation_groups

    bins = [
        DepthBin(c, a, a + 10, 12, 10)
        for c, a in [
            ("chr3", 60),
            ("X", 155800000),
            ("3", 30),
            ("chrX", 50000),
            ("X", 4000000),
            ("2", 10),
        ]
    ]
    groups = list(_segmentation_groups(bins, [1, 2, 3, 4, 5, 6], "GRCh38"))
    assert [(c, par, [lr for _, lr in pairs]) for c, par, pairs in groups] == [
        ("chr3", False, [3, 1]),
        ("chrX", True, [4]),
        ("chrX", False, [5]),
        ("chrX", True, [2]),
        ("chr2", False, [6]),
    ]
    with pytest.raises(ValueError, match="Overlapping"):
        list(_segmentation_groups(bins[:1] * 2, [1, 1], "GRCh38"))


def test_cram_windows_bound_both_sparse_gaps_and_dense_spans():
    from flyby import Variant
    from flyby.reads import _pileup_windows, _target_windows

    spans = [(i, i + 100) for i in range(0, 105_000, 5000)] + [(150_000, 150_100)]
    assert [len(group) for group in _target_windows(spans, max_gap=10_000)] == [20, 1, 1]
    sites = [Variant("1", pos + 1, "A", "T") for pos, _ in spans]
    assert [len(group) for _, group in _pileup_windows(sites, cram=True)] == [20, 1, 1]
    assert [len(group) for _, group in _pileup_windows(sites)] == [2] * 10 + [1, 1]
