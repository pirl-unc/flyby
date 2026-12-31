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
