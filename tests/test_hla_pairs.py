"""Cross-assay blind typing and reference-independent controls."""

import csv
import random
from collections import Counter
from pathlib import Path

import numpy as np
import pytest

from benchmarks.hla_assays import load_truth
from benchmarks.hla_capture import capture
from flyby.hla import encode_kmers_2bit, iter_bam_region_sequences
from flyby.hla_pairs import _compatibility, _shortlist, _union, read_evidence
from flyby.hla_typing import _observations, hla_from_alignments, infer_hla_candidates


def reverse(seq):
    return seq.translate(str.maketrans("ACGT", "TGCA"))[::-1]


def test_batch_word_depth_and_fallback_order_match_scalar():
    rng = random.Random(203)
    a, b = ("".join(rng.choices("ACGT", k=840)) for _ in range(2))
    reads = ["", a[:10], a[10:21], a, a, b, reverse(a), a + "NN" + b, b.lower(), "N" * 21, "C" * 50, a[:24]] * 1200
    words = np.array(sorted(set(encode_kmers_2bit(a + b + "C" * 24))), dtype=np.uint64)
    depth, signatures, spans = read_evidence(iter(reads), words)
    expected, windows = _observations(iter(reads), set(words.tolist()), 21)
    np.testing.assert_array_equal(depth, [expected[w] for w in words.tolist()])
    assert spans == windows
    assert len(signatures) == 3
    assert sorted(signatures.values()) == [1200, 2400, 3600]


def test_long_read_windows_cannot_each_vote_as_a_read():
    matrix = np.zeros((2, 320), dtype=np.uint8)
    matrix[0, :160] = 1
    matrix[1, 160:] = 1
    signatures = Counter({np.arange(320, dtype=np.int32).tobytes(): 3})
    matches, weights = _compatibility(signatures, matrix, np.arange(320))
    union, gain = _union(matches, weights)
    np.testing.assert_allclose(union, [[1.5, 3], [3, 1.5]])
    assert gain[0, 1] == pytest.approx(1.5)


@pytest.mark.parametrize("assay", ["rna", "genomic"])
def test_linkage_distinguishes_pairs_with_identical_word_depths(assay):
    rng = random.Random(473)
    template = "".join(rng.choices("ACGT", k=2000))

    def make(x, y):
        return template[:445] + x + template[446:1218] + y + template[1219:]

    refs = {
        f"HLA-A*{n}": make(x, y)
        for n, x, y in [("01:01", "A", "G"), ("02:01", "G", "T"), ("03:01", "A", "T"), ("11:01", "G", "G")]
    }
    a, b, c, d = refs.values()
    assert Counter(encode_kmers_2bit(a) + encode_kmers_2bit(b)) == Counter(encode_kmers_2bit(c) + encode_kmers_2bit(d))
    for pair in [(a, b), (c, d)]:
        expected = {n: s for n, s in refs.items() if s in pair}
        assert infer_hla_candidates([pair[0], reverse(pair[1])] * 40, refs, **{assay: True}) == expected
    separated = [r for s in (a, b) for r in (s[:1000], s[1000:])] * 40
    assert not infer_hla_candidates(separated, refs, **{assay: True})


def test_shorter_fully_covered_record_survives_flanking_sequence():
    # Hundreds of incomplete longer templates have more total hits.
    rows = (np.arange(2000), *(np.arange(3000) for _ in range(250)))
    sizes = np.array([len(row) for row in rows])
    weight = np.ones(3000)
    weight[2400:] = 0
    hits = np.array([2000] + [2400] * 250)
    assert 0 in _shortlist(rows, hits, sizes, weight, np.zeros(len(rows)), np.zeros(len(rows)))


def test_hla_contig_reads_selected_by_gene_but_typed_from_sequence(tmp_path):
    pysam = pytest.importorskip("pysam")
    rng = random.Random(211)
    a, b = ("".join(rng.choices("ACGT", k=2100)) for _ in range(2))
    refs = {"HLA-B*08:01": a, "HLA-B*40:02": b}
    header = {"SQ": [{"SN": name, "LN": 4000} for name in ["HLA-B*07:02:01", "HLA-C*06:02"]]}
    path = tmp_path / "test.bam"
    with pysam.AlignmentFile(path, "wb", header=header) as bam:
        for tid, flag, s, n in [
            (0, 0, a, 10),
            (0, 0, b, 8),
            (0, 256, a, 5),
            (0, 1024, b, 4),
            (0, 2048, a, 6),
            (1, 0, b, 5),
        ]:
            for i in range(n):
                record = pysam.AlignedSegment()
                record.query_name = f"r{tid}_{flag}_{s[:10]}_{i}"
                record.reference_id = tid
                record.reference_start = 1
                record.flag = flag
                record.query_sequence = s
                record.cigarstring = f"{len(s)}M"
                bam.write(record)
    pysam.index(str(path))
    assert list(iter_bam_region_sequences(path, "chr6:1-100", gene="HLA-B")) == [a] * 10 + [b] * 8
    counts, calls, _, _ = hla_from_alignments(
        {"normal": path}, (), refs, fasta=None, genome_build="GRCh38", backend="numpy"
    )
    assert calls == refs
    assert counts["normal"] == {"HLA-B*08:01": 10, "HLA-B*40:02": 8}


def test_assay_manifest_has_disjoint_donors_and_complete_pairs(tmp_path):
    root = Path(__file__).resolve().parents[1] / "benchmarks"
    with (root / "hla_assays.tsv").open() as stream:
        rows = list(csv.DictReader(stream, delimiter="\t"))
    seen = Counter((r["donor"], r["assay"]) for r in rows)
    with (root / "geuvadis.tsv").open() as stream:
        prior = {r["file"].split(".")[0] for r in csv.DictReader(stream, delimiter="\t")}
    fresh = {d for d, a in seen if d != "HG002"}
    assert len(fresh) == 12 and fresh.isdisjoint(prior)
    assert len(rows) == 40 and all(n == 1 for n in seen.values())
    assert all((d, a) in seen for d in fresh for a in ("rna", "wes", "wgs"))
    assert all(("HG002", a) in seen for a in ("wes", "illumina", "hifi", "ont"))
    truth = tmp_path / "truth.tsv"
    truth.write_text("NA1 YRI 01:01 01:01 35:08 38:01 04:01 12:03\n")
    assert load_truth(truth)["NA1"]["HLA-A"] == {"HLA-A*01:01"}


def test_capture_samples_genomic_sequence_and_preserves_seed():
    rng = random.Random(13)
    genomic = "".join(rng.choices("ACGT", k=3000))
    coding = genomic[400:700] + genomic[1400:1700]
    read = capture(genomic, coding, random.Random(1), 0)
    assert 1200 <= len(read) <= 2200 and (read in genomic or reverse(read) in genomic)
    assert read == capture(genomic, coding, random.Random(1), 0)
