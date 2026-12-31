"""Record parity at VCF and report batch boundaries."""

import csv
import gzip
from dataclasses import replace

import pytest

import flyby
from flyby.variants import allele_counts


def test_mixed_ad_batches_are_ordered_and_lossless(tmp_path):
    path = tmp_path / "calls.vcf.bgz"
    with gzip.open(path, "wt") as out:
        out.write("#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tT\n")
        for i in range(1, 4100):
            out.write(f"chr1\t{i}\t.\tC\tT\t22.4\tPASS\t.\tGT:GQ:DP:AD:VAF:PL\t1/1:21:27:19,8:0.296296:22,26,0\n")
        out.write("1\t4100\t.\tC\tG,T\t.\tPASS\tANN=G|stop_gained|HIGH|B2M\tAD\t5,2,3\n")
        out.write("1\t4101\t.\tC\tA\t.\tPASS\t.\tAD\t0,0\n")
        out.write("1\t4102\t.\tC\tA\t.\tPASS\t.\tAD\t20,0\n")
    rows = list(flyby.read_variants(path))
    assert [v.pos for v in rows[:4099]] == list(range(1, 4100))
    assert all(v.depth == 27 and v.alt_count == 8 and v.vaf == 8 / 27 for v in rows[:4099])
    assert [(v.alt, v.depth, v.vaf, v.coding) for v in rows[-4:]] == [
        ("G", 10, 0.2, True),
        ("T", 10, 0.3, False),
        ("A", 0, None, False),
        ("A", 20, 0, False),
    ]


def test_incomplete_ad_does_not_inflate_multiallelic_vaf():
    assert allele_counts(["AD"], "10,5,.", 1) == (None, None, None)
    assert allele_counts(["AD", "DP"], "10,5,.:30", 1) == (30, 5, 5 / 30)
    with pytest.raises(ValueError, match="negative"):
        allele_counts(["AD"], "10,-1", 1)


def test_tsv_and_arrow_preserve_nulls_and_sample_scope(tmp_path):
    variants = [
        flyby.Variant("1", 1, "a", "c", 50, 20),
        flyby.Variant("1", 2, "a", "t", 40, 0, rna_depth=20, rna_alt=0),
    ]
    p = flyby.run(variants=variants, purity=1.0, sample_id="chosen", backend="numpy", output_dir=tmp_path)
    first = p.clonality.variants[0]
    p.clonality.variants += (replace(first, sample_id="other", cellular_prevalence=0.01),)
    rows = list(flyby.mutation_table(p))
    assert rows[0]["ccf"] == first.cellular_prevalence
    with (tmp_path / "mutations.tsv").open() as f:
        assert list(csv.DictReader(f, delimiter="\t")) == [
            {key: "" if value is None else str(value) for key, value in row.items()} for row in rows
        ]
    pytest.importorskip("pyarrow")
    batches = list(flyby.mutation_batches(p, batch_size=1))
    assert len(batches) == 2 and batches[0].schema == batches[1].schema
    assert [row for batch in batches for row in batch.to_pylist()] == rows


@pytest.mark.parametrize("compressed", [True, False])
def test_batch_scalar_equivalence_for_mixed_and_partial_records(tmp_path, monkeypatch, compressed):
    import re

    from flyby import variants

    path = tmp_path / ("mixed.vcf.gz" if compressed else "mixed.vcf")
    with (gzip.open(path, "wt") if compressed else path.open("w")) as stream:
        stream.write(
            '##INFO=<ID=CSQ,Number=.,Type=String,Description="Format: Allele|SYMBOL|Consequence|ALLELE_NUM">\n'
            "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tT\n"
            "1\t1\t.\tA\tG\t.\tPASS\t.\tGT:AD\t0/1:0,6\n"
            "1\t2\t.\tAC\tA,ACT\t.\tPASS\tCSQ=-|X|stop_gained|1,T|Y|frameshift_variant|2\tAD:DP\t15,7:30\n"
            "1\t3\t.\tT\tG\t.\tPASS\t.\tAD\t28,0\n"
            "1\t4\t.\tT\tA\t.\tPASS\t.\tAD\t\n"
            "1\t5\t.\tC\tT\t.\tPASS\tANN=T|missense_variant|MODERATE|B2M\tDP:AF\t35:0.2\n"
            "1\t6\t.\tA\tC\t.\tPASS\t.\tAD\t0008,3"
        )
    direct = list(variants.read_variants(path))
    monkeypatch.setattr(variants, "_SIMPLE_AD", re.compile(r"(?!)"))
    assert direct == list(variants.read_variants(path))
    assert len(direct) == 7
    assert direct[3].alt_count == 0 and direct[4].alt_count is None
    assert direct[1].effects == (("X", "stop_gained"),) and direct[2].effects == (("Y", "frameshift_variant"),)


def test_mutation_writers_round_trip_quoted_fields_and_empty_tables(tmp_path):
    pytest.importorskip("pyarrow")
    from benchmarks.variant_io import validate, write_arrow, write_buffered

    empty = flyby.run(typed_alleles=["A*01:01"], backend="numpy")
    assert list(flyby.mutation_batches(empty)) == []
    assert list(flyby.mutation_table(empty)) == []
    mutations = [
        flyby.Variant("1", 12, "A", "G", 33, 7, normal_depth=15, normal_alt=0, effects=(("A\tB", 'x"y'),)),
        flyby.Variant("X", 33, "G", "GA", rna_depth=12, rna_alt=0),
    ]
    profile = flyby.run(variants=mutations, purity=0.7, backend="numpy")
    for writer in (write_buffered, write_arrow):
        dest = tmp_path / writer.__name__
        writer(dest, empty)
        validate(dest, empty)
        writer(dest, profile)
        validate(dest, profile)


def test_identical_repeats_keep_earlier_observations_and_normalize_effects():
    from flyby.variants import merge_variants

    first = flyby.Variant("1", 101, "A", "T", 12, 5, normal_depth=20, normal_alt=0, rna_depth=15, rna_alt=4)
    deep = replace(first, depth=50, alt_count=15, vaf=None)
    copies = (first, replace(first), deep, replace(deep))
    assert merge_variants(copies) == (deep,)
    for change in (dict(alt_count=4), dict(normal_alt=1), dict(rna_alt=0), dict(vaf=0.1)):
        with pytest.raises(ValueError, match="Conflicting"):
            merge_variants((*copies, replace(first, **change)))
    annotated = replace(first, effects=(("Y", "stop_gained"), ("X", "missense_variant")) * 2)
    assert merge_variants((annotated, annotated))[0].effects == (("X", "missense_variant"), ("Y", "stop_gained"))
