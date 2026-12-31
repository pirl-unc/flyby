"""Copy-number, purity, ploidy, WGD, PAR1/PAR2, and male chrX segmentation tests."""

from __future__ import annotations

from pathlib import Path

import flyby
from flyby import DepthBin, infer_sex_karyotype, is_par_interval, load_depth_bins_json, lookup_segment, profile_cn

FIXTURE_CN = Path(__file__).parent / "fixtures" / "real_melanoma_shard_cn_bins.json"


def make_synthetic_male_genome() -> list[DepthBin]:
    """Build a realistic male XY genome with diploid chr1, 2+0 LOH chr9, PAR1 diploid chrX, and hemizygous chrX."""
    bins: list[DepthBin] = []
    # chr1: diploid 1+1 (20 bins)
    for i in range(20):
        bins.append(
            DepthBin(
                chrom="chr1",
                start=i * 1_000_000,
                end=(i + 1) * 1_000_000,
                tumor_depth=40.0,
                normal_depth=40.0,
                gc_fraction=0.42,
                minor_baf=0.47,
                n_het_snps=50,
            )
        )
    # chr9: copy-neutral LOH 2+0 (20 bins)
    for i in range(20):
        bins.append(
            DepthBin(
                chrom="chr9",
                start=i * 1_000_000,
                end=(i + 1) * 1_000_000,
                tumor_depth=40.0,
                normal_depth=40.0,
                gc_fraction=0.42,
                minor_baf=0.05,
                n_het_snps=50,
            )
        )
    # chr7: 3+1 gain (20 bins, depth ratio = 2x for pure tumor -> 80x at purity=0.90 -> 0.1*2 + 0.9*4 = 3.8 -> 76x)
    for i in range(20):
        bins.append(
            DepthBin(
                chrom="chr7",
                start=i * 1_000_000,
                end=(i + 1) * 1_000_000,
                tumor_depth=76.0,
                normal_depth=40.0,
                gc_fraction=0.42,
                minor_baf=0.26,
                n_het_snps=50,
            )
        )
    # Zero-normal-depth centromere bins that must be excluded before normalization
    bins.append(DepthBin(chrom="chr1", start=125_000_000, end=126_000_000, tumor_depth=0.0, normal_depth=0.0))

    # Male chrX PAR1 (0..2 Mb): diploid normal depth ~40, tumor 2+0 LOH
    for i in range(2):
        bins.append(
            DepthBin(
                chrom="chrX",
                start=i * 1_000_000,
                end=(i + 1) * 1_000_000,
                tumor_depth=40.0,
                normal_depth=40.0,
                gc_fraction=0.42,
                minor_baf=0.04,
                n_het_snps=30,
            )
        )
    # Male non-PAR chrX (10..30 Mb): hemizygous normal depth ~20, tumor 2 copies (~40), with noisy false-het minor_baf
    # that MUST be ignored rather than fragmenting chrX into spurious segments.
    for i in range(10, 30):
        noisy_baf = 0.02 if i % 2 == 0 else 0.38
        bins.append(
            DepthBin(
                chrom="chrX",
                start=i * 1_000_000,
                end=(i + 1) * 1_000_000,
                tumor_depth=40.0,
                normal_depth=20.0,
                gc_fraction=0.42,
                minor_baf=noisy_baf,
                n_het_snps=5,
            )
        )
    # Male chrY (non-PAR): normal depth ~20, tumor lost (~1.5)
    for i in range(5, 15):
        bins.append(
            DepthBin(
                chrom="chrY",
                start=i * 1_000_000,
                end=(i + 1) * 1_000_000,
                tumor_depth=1.5,
                normal_depth=20.0,
                gc_fraction=0.42,
                minor_baf=0.0,
                n_het_snps=0,
            )
        )
    return bins


def test_par_and_sex_karyotype_inference():
    bins = make_synthetic_male_genome()
    assert is_par_interval("chrX", 0, 1_000_000, "GRCh38") is True
    assert is_par_interval("chrX", 10_000_000, 11_000_000, "GRCh38") is False
    assert infer_sex_karyotype(bins, genome_build="GRCh38") == "XY"


def test_male_non_par_chrx_ignores_noisy_baf_and_excludes_zero_depth(tmp_path: Path):
    bins = make_synthetic_male_genome()
    out_tsv = tmp_path / "cn_segments.tsv"
    res = profile_cn(bins, genome_build="GRCh38", backend="numpy", output_tsv=out_tsv)

    assert res.inferred_sex == "XY"
    assert res.excluded_zero_depth_bins == 1
    assert 0.80 <= res.purity <= 1.00

    # Non-PAR chrX should stay a single clean segment (not fragmented by alternating noisy_baf).
    non_par_x = [s for s in res.segments if s.chrom == "chrX" and not s.is_par]
    assert len(non_par_x) == 1
    assert non_par_x[0].minor_baf is None
    assert non_par_x[0].cn_minor == 0
    assert non_par_x[0].cn_major >= 2

    # PAR1 chrX should remain diploid-scaled and marked is_par=True with LOH detected.
    par_x = [s for s in res.segments if s.chrom == "chrX" and s.is_par]
    assert len(par_x) == 1
    assert par_x[0].loh is True

    # chr9 copy-neutral LOH detected cleanly.
    seg9 = lookup_segment(res.segments, "chr9", 5_000_000, 6_000_000)
    assert seg9 is not None and seg9.loh is True and seg9.cn_minor == 0

    # 1-based inclusive TSV header check.
    tsv_lines = out_tsv.read_text(encoding="utf-8").splitlines()
    assert tsv_lines[0].startswith("chrom\tstart\tend\tcn_major\tcn_minor\tcn_total")
    first_cols = tsv_lines[1].split("\t")
    assert int(first_cols[1]) >= 1


def test_somatic_vaf_anchoring_and_parakeet_numpy_parity():
    bins = make_synthetic_male_genome()
    # Clonal diploid chr1 mutations at VAF ~ 0.45 anchor purity near 0.90.
    vafs = [("chr1", 500_000 + i * 200_000, 0.45) for i in range(40)]
    res_np = profile_cn(bins, somatic_vafs=vafs, rna_purity_prior=0.90, backend="numpy")
    res_auto = profile_cn(bins, somatic_vafs=vafs, rna_purity_prior=0.90, backend="auto")

    assert res_np.somatic_vaf_anchored is True
    assert abs(res_np.purity - res_auto.purity) <= 0.02
    assert abs(res_np.ploidy - res_auto.ploidy) <= 0.10


def test_real_melanoma_wgs_shard_fixture():
    bins = load_depth_bins_json(FIXTURE_CN)
    res = flyby.profile_cn(bins, genome_build="GRCh38", backend="auto")

    assert res.inferred_sex == "XY"
    assert res.excluded_zero_depth_bins > 0
    assert res.purity >= 0.85

    # chr6p MHC locus is balanced (no LOH), chrY is lost (cn_total == 0).
    mhc_seg = lookup_segment(res.segments, "chr6", 29_941_260, 31_357_187)
    assert mhc_seg is not None
    assert mhc_seg.cn_minor >= 1
    assert mhc_seg.loh is False

    chry_segs = [s for s in res.segments if s.chrom == "chrY" and not s.is_par]
    assert chry_segs
    assert all(s.cn_total == 0 for s in chry_segs)


def test_pars_do_not_span_the_entire_chromosome():
    bins = make_synthetic_male_genome()
    bins.append(DepthBin("X", 155_800_000, 155_900_000, 40, 40))
    segs = [s for s in profile_cn(bins, backend="numpy").segments if s.chrom == "chrX"]
    assert [s.is_par for s in segs] == [True, False, True]
    assert segs[0].end <= segs[1].start and segs[1].end <= segs[2].start


def test_xx_grch37_with_gc_variation_breakpoints_and_y_noise():
    from dataclasses import replace

    bins = []
    for i, b in enumerate(make_synthetic_male_genome()):
        if b.chrom == "chrY":
            b = replace(b, normal_depth=1.0 if b.start == 5000000 else 0.0, tumor_depth=0.0)
        if b.chrom == "chrX":
            b = replace(b, tumor_depth=40.0, normal_depth=40.0, minor_baf=0.035)
        bins.append(replace(b, gc_fraction=0.35 + (i % 3) * 0.05))
    result = profile_cn(bins, genome_build="GRCh37", sv_breakpoints={"chr1": [5000000, 25000000]}, backend="numpy")
    assert result.inferred_sex == "XX"
    assert any(s.chrom == "chrX" and not s.is_par and s.minor_baf is not None and s.loh for s in result.segments)
