"""Depth truncation and conflicting observations must not fabricate genotype support."""

import gzip
from dataclasses import replace
from itertools import permutations

import pytest

import flyby as f
from flyby.variants import merge_variants


@pytest.mark.parametrize("suffix", ["yaml", "yaml.gz", "yaml.bgz", "yaml.BGZF"])
def test_saved_counts_and_compressed_screen_roundtrip(tmp_path, suffix):
    target = tmp_path / ("screen." + suffix)
    old = f.screen(
        typed_alleles=["B*08:01", "B*40:02"], hla_rna_counts={"B*08:01": 40, "B*40:02": 10}, output_yaml=target
    )
    if suffix != "yaml":
        with gzip.open(target, "rt") as stream:
            assert "flyby.screen" in stream.read()
    restored = f.load_screen_yaml(target)
    assert old.typed_alleles == restored.typed_alleles
    assert [a.rna_reads for a in f.run(screen_result=restored).hla_immune.alleles] == [40, 10]


@pytest.mark.parametrize("trailing", ["", ",."])
@pytest.mark.parametrize("dp", [".", "120"])
def test_missing_multiallelic_denominators(tmp_path, trailing, dp):
    path = tmp_path / "multi.vcf"
    path.write_text(
        "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\ttumor\tnormal\n"
        f"1\t45\t.\tA\tT,C\t.\tPASS\t.\tDP:AD\t{dp}:80,20{trailing}\t{dp}:95,5{trailing}\n"
    )
    first, second = f.read_variants(path)
    assert (first.depth, first.alt_count, first.vaf) == ((120, 20, 1 / 6) if dp.isdigit() else (None, None, None))
    assert first.normal_vaf == (5 / 120 if dp.isdigit() else None)
    assert second.vaf is None


@pytest.mark.parametrize("measure", ["alt_count", "normal_alt", "rna_alt"])
def test_conflicting_observations_are_detected_in_either_order(measure):
    a = f.Variant("1", 8, "A", "T", 100, 0, normal_depth=100, normal_alt=0, rna_depth=100, rna_alt=0)
    b = replace(a, **{measure: 25}, vaf=None)
    deeper = replace(a, depth=150, normal_depth=150, rna_depth=150)
    for pair in (*permutations([a, b]), *permutations([a, b, deeper])):
        with pytest.raises(ValueError, match=r"Conflicting .* ALT"):
            merge_variants(pair)
    assert merge_variants([a, a]) == (a,)


def test_zero_support_in_shared_rna_vcf_does_not_enter_dna(tmp_path):
    path = tmp_path / "mixed.vcf"
    path.write_text(
        "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\ttumor\trna\n"
        "1\t51\t.\tA\tT,C\t.\tPASS\t.\tGT:AD\t1/2:0,0,0\t0/1:15,5,0\n"
    )
    p = f.run(somatic_vcf=path, rna_vcf=path, tumor_sample="tumor", rna_sample="rna")
    assert not p.mutations
    assert p.rna_context.variant_counts["chr1:51:A:T"] == (20, 5)


def test_partial_ad_uses_dp_and_independent_af_for_missing_alt(tmp_path):
    path = tmp_path / "partial.vcf"
    path.write_text(
        "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\ttumor\n"
        "1\t51\t.\tA\tT,C\t.\tPASS\t.\tDP:AD:AF\t100:80,15,.:0.15,0.05\n"
    )
    first, second = f.read_variants(path)
    assert (first.depth, first.alt_count) == (100, 15)
    assert (second.depth, second.alt_count) == (100, 5)
