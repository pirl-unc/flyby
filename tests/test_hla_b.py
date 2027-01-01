import csv
from collections import Counter

import numpy as np
import pytest

from benchmarks.hla_b import prefer_shorter
from benchmarks.hla_validation import rows
from flyby.hla import encode_kmers_2bit
from flyby.hla_pairs import read_evidence


@pytest.mark.parametrize("k", [15, 21, 31])
def test_alternate_word_lengths_count_once_per_fragment(k):
    a = "GATTACAGCTAGGA" * 8
    b = "ACGGTCAACTTGGA" * 7
    reads = [a + "N" + b, a, a, b, "N" * 50]
    reference = Counter()
    for fragment in reads:
        reference.update(set(encode_kmers_2bit(fragment, k)))
    keys = sorted(reference)
    depth, _, _ = read_evidence(reads, np.array(keys, dtype=np.uint64), k=k)
    assert depth.tolist() == [reference[x] for x in keys]


def test_short_word_cross_check_requires_evidence_for_both_names():
    first = dict(alleles=["a", "b"], fragments=100, evidence_score=1.4)
    second = dict(first, alleles=["a", "c"])
    base = dict(status="pair", alternatives=[first, second], evidence_tie=True)
    shorter = dict(
        status="pair", alternatives=[dict(second, fragments=112, evidence_score=1.5), first], evidence_tie=False
    )
    assert prefer_shorter(base, shorter)
    assert not prefer_shorter(dict(base, evidence_tie=False), shorter)
    assert not prefer_shorter(dict(base, status="single"), shorter)
    assert not prefer_shorter(base, dict(shorter, status="tied"))
    assert not prefer_shorter(base, dict(shorter, alternatives=[second, first]))
    assert not prefer_shorter(base, dict(shorter, alternatives=shorter["alternatives"][:1]))


def test_b_test_families_are_disjoint():
    with open("benchmarks/hla_b.tsv") as src:
        records = list(csv.DictReader(src, delimiter="\t"))
    families = {r["family"] for r in records}
    assert len(records) == len(families) == 60
    assert not families.intersection(r["family"] for r in rows())
    with open("benchmarks/hla_exomes.tsv") as src:
        assert not families.intersection(r["family"] for r in csv.DictReader(src, delimiter="\t"))
