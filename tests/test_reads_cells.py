"""Small indexed alignments and cluster-level evidence with known expected observations."""

from pathlib import Path

import numpy as np
import pytest

from flyby import CellData, Variant, infer_hla_candidates, profile_cells, read_qc, run
from flyby.reads import pileup_counts

A = "GACGCTATTCTATAGCCAACCTATCATATCGTTAATTCCCGGTTTGGGGTAACCTAAACT"
B = "TTGGCTGTTAGCCTTGGCTACTCGTCTGGGAGACTTCGGGTCTTCGCTACTGAAGTTGCA"
PANEL = {"HLA-A*01:01": A, "HLA-A*02:01": B}


def bam(path: Path, seqs: list[str], *, chrom="1", start=0, barcodes=()):
    pysam = pytest.importorskip("pysam")
    header = {"HD": {"VN": "1.6", "SO": "coordinate"}, "SQ": [{"SN": chrom, "LN": start + len(seqs[0])}]}
    with pysam.AlignmentFile(str(path), "wb", header=header) as out:
        for i, seq in enumerate(seqs):
            rec = pysam.AlignedSegment()
            rec.query_name = f"read{i}"
            rec.query_sequence = seq
            rec.query_qualities = [35] * len(seq)
            rec.reference_id = 0
            rec.reference_start = start
            rec.mapping_quality = 55
            rec.cigarstring = f"{len(seq)}M"
            if barcodes:
                rec.set_tag("CB", barcodes[i])
            out.write(rec)
    pysam.index(str(path))
    return path


def test_read_qc_detects_spikein_but_never_infers_from_unmapped(tmp_path):
    pytest.importorskip("pysam")
    fasta = tmp_path / "markers.fa"
    fasta.write_text(f">spikein\n{A}\n")
    reads = tmp_path / "reads.fq"
    reads.write_text(f"@r1\n{A}\n+\n{'I' * len(A)}\n@r2\n{B}\n+\n{'I' * len(B)}\n")
    assert read_qc(reads)["nonhuman_reads"] is None
    p = run(reads=reads, contaminant_fasta=fasta)
    q = p.qc["read_qc"]["reads"]
    assert q["nonhuman_matches"] == {"spikein": 1}
    assert q["primary_reads"] == 2 and q["q20_fraction"] == 1
    b = bam(tmp_path / "other.bam", [B] * 4, chrom="decoy")
    stats = read_qc(b, nonhuman_contigs={"decoy": "control"})
    assert stats["index_totals"]["nonhuman_contigs"] == {"decoy": 4}
    assert stats["nonhuman_matches"] == {"control": 4}


def test_candidate_tie_and_missing_evidence():
    assert infer_hla_candidates([A] * 5 + [B] * 5, PANEL) == PANEL
    assert infer_hla_candidates([A] * 2, PANEL) == {}
    assert infer_hla_candidates([A] * 8, dict.fromkeys(PANEL, A)) == {}


def test_automatic_hla_from_unprefixed_chromosome(tmp_path):
    b = bam(tmp_path / "rna.bam", [A] * 25 + [B] * 5, chrom="6", start=29942001)
    refs = tmp_path / "refs.fa"
    refs.write_text(f">HLA-A*01:01\n{A}\n>HLA-A*02:01\n{B}\n")
    p = run(rna_bam=b, hla_fasta=refs, backend="numpy")
    assert all(a.inferred for a in p.hla_immune.alleles)
    assert sorted(a.rna_reads for a in p.hla_immune.alleles) == [5, 25]
    assert all(a["status"] == "unresolvable" for a in p.hla_immune.to_vaxrank_mhc_allele_status()["alleles"])


def test_matched_bams_fill_counts_baf_and_transcript_support(tmp_path):
    dna = "A" * 60
    alt = "A" * 19 + "TCT" + "A" * 38
    tumor = bam(tmp_path / "tumor.bam", [dna] * 15 + [alt] * 5)
    normal = bam(tmp_path / "normal.bam", [dna] * 10 + [alt] * 10)
    rna = bam(tmp_path / "rna.bam", [dna] * 18 + [alt] * 2)
    germline = tmp_path / "germline.vcf"
    germline.write_text(
        "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n"
        + "".join(f"1\t{20 + i}\t.\tA\t{a}\t.\tPASS\t.\n" for i, a in enumerate("TCT"))
    )
    variant = Variant("1", 20, "A", "T")
    p = run(variants=[variant], tumor_bam=tumor, normal_bam=normal, rna_bam=rna, germline_vcf=germline, backend="numpy")
    assert p.qc["germline_comparison"]["n_hets"] == 3
    assert p.cn.segments[0].minor_baf == 0.25
    assert p.mutations[0].rna_alt == 2 and p.mutations[0].alt_count == 5
    assert p.mutations[0].normal_alt == 10 and p.clonality is None
    assert pileup_counts(tumor, [Variant("1", 60, "A", "T")])["bulk"]["chr1:60:A:T"] == (20, 0)
    with pytest.raises(ValueError, match="same file"):
        run(tumor_bam=tumor, normal_bam=tumor)
    bed = tmp_path / "capture.bed"
    bed.write_text("1\t0\t30\n1\t30\t60\n")
    wes = run(tumor_bam=tumor, normal_bam=normal, targets=bed, assay="wes", backend="numpy")
    assert wes.cn.segments[0].n_bins == 2
    assert not wes.cn.purity_identifiable


def small_matrix():
    names = [f"cell{i}" for i in range(10)]
    genes = ["B2M", "TAP1", "HLA-A", "CD274", "TAP2", "JAK1"]
    matrix = np.array([[200, 180, 160, 12, 10, 12]] * 5 + [[10, 10, 10, 200, 180, 160]] * 5)
    positions = {g: ("1", 100 * i) for i, g in enumerate(genes)}
    return CellData(matrix, names, genes, ["cancer"] * 5 + ["control"] * 5, positions)


def test_cluster_comparisons_and_missing_coverage():
    data = small_matrix()
    known = "chr1:10:A:G"
    extra = "chr1:15:T:C"
    alleles = {c: dict(zip(PANEL, (8, 2) if i < 5 else (5, 5), strict=True)) for i, c in enumerate(data.cells)}
    variants = {c: {known: (4, int(i < 3)), extra: (4, int(i < 4))} for i, c in enumerate(data.cells)}
    p = profile_cells(data, variants=variants, known_sites=[known], hla=alleles, window_genes=3)
    assert p.candidate == "cancer"
    assert len(p.windows) == 4 and p.windows[0]["median_log2_fold"] > 2 and p.windows[1]["median_log2_fold"] < -2
    assert p.alleles[0]["fraction"] == 0.8
    assert p.membership[3]["seed_or_recruitment_round"] == 1
    assert p.membership[4]["seed_or_recruitment_round"] is None
    assert any(r["gene"] == "B2M" and r["log2_fold"] > 2 and r["cluster"] == "cancer" for r in p.expression)
    no_control = {c: variants[c] for c in data.cells[:5]}
    assert profile_cells(data, variants=no_control, known_sites=[known]).candidate is None
    with pytest.raises(ValueError, match="barcodes"):
        profile_cells(data, hla={"wrong": {"A*01:01": 100}})


def test_cb_tagged_transcript_mismatch_discovery_and_refinement(tmp_path):
    pysam = pytest.importorskip("pysam")
    data = small_matrix()
    ref = tmp_path / "ref.fa"
    ref.write_text(">1\n" + "A" * 600 + "\n")
    pysam.faidx(str(ref))
    seqs = ["A" * 99 + ("G" if i < 3 else "A") + "A" * 249 + ("T" if i < 4 else "A") + "A" * 250 for i in range(10)]
    b = bam(tmp_path / "cell.bam", seqs, barcodes=data.cells)
    p = run(
        cells=data, cell_bam=b, cell_reference=ref, variants=[Variant("1", 100, "A", "G")], output_dir=tmp_path / "out"
    )
    assert p.cells.candidate == "cancer"
    assert {r["mutation_id"] for r in p.cells.variants if r["enriched"]} == {"chr1:100:A:G", "chr1:350:A:T"}
    assert p.cells.membership[3]["seed_or_recruitment_round"] == 1
    assert len(p.mutations) == 1
    assert (tmp_path / "out/cell_membership.tsv").exists()


def test_sparse_unlabelled_cells_split():
    sparse = pytest.importorskip("scipy.sparse")
    data = small_matrix()
    p = profile_cells(CellData(sparse.csr_matrix(data.counts), data.cells, data.genes))
    assert sorted(p.sizes.values()) == [5, 5] and p.candidate is None


def test_cell_bam_hla_balance_without_bulk_counts(tmp_path):
    matrix = small_matrix()
    b = bam(tmp_path / "hla.bam", [A] * 7 + [B] * 3, start=29_942_010, chrom="chr6", barcodes=matrix.cells)
    p = run(cells=matrix, cell_bam=b, typed_alleles=list(PANEL), allele_sequences=PANEL, backend="numpy")
    first = next(a for a in p.cells.alleles if a["allele"] == "HLA-A*01:01" and a["cluster"] == "control")
    assert first["fraction"] == 0.4
    assert all(a.rna_fraction is None for a in p.hla_immune.alleles)


def test_hla_pair_fits_both_alleles_and_ignores_shared_locus_words():
    # A mosaic reference explains more of a mixture than either true allele alone.
    # It cannot explain the entire mixture paired with either of them.
    panel = {**PANEL, "HLA-A*03:01": A[:48] + "N" + B[:48], "HLA-B*08:01": A[:26]}
    assert infer_hla_candidates([A, B] * 4, panel) == PANEL
    # The shared 26 bases cannot establish either locus.
    assert not infer_hla_candidates([A[:26]] * 8, panel)
    # Unresolved duplicates at one allele should not hide its identifiable partner.
    assert infer_hla_candidates([A, B] * 4, {**PANEL, "HLA-A*03:01": A}) == {"HLA-A*02:01": B}


def test_hla_longer_reads_resolve_pair_without_changing_short_word_hits():
    template = A + B

    def allele(x, y):
        return template[:22] + x + template[23:54] + y + template[55:]

    panel = {
        "HLA-A*01:01": allele("A", "A"),
        "HLA-A*02:01": allele("C", "C"),
        "HLA-A*03:01": allele("C", "A"),
        "HLA-A*24:02": allele("A", "C"),
    }
    reads = [allele("A", "A"), allele("C", "C")] * 4
    assert infer_hla_candidates([part for r in reads for part in (r[:54], r[23:70], r[55:])], panel) == {}
    assert set(infer_hla_candidates(reads, panel)) == {"HLA-A*01:01", "HLA-A*02:01"}


def test_unplaced_markers_and_alt_bias(tmp_path):
    pysam = pytest.importorskip("pysam")
    path = tmp_path / "mixed.bam"
    marker = tmp_path / "markers.fa"
    marker.write_text(f">test_spike\n{A}\n")
    header = {"HD": {"VN": "1.6", "SO": "coordinate"}, "SQ": [{"SN": "chr1", "LN": 100}]}
    with pysam.AlignmentFile(str(path), "wb", header=header) as out:
        for i in range(21):
            read = pysam.AlignedSegment()
            read.query_name = f"frag{i}"
            read.query_sequence = ("C" * 60 if i < 15 else "C" * 19 + "G" + "C" * 40) if i < 20 else A
            read.query_qualities = [35] * 60
            if i == 20:
                read.flag = 4
            else:
                read.reference_id = 0
                read.reference_start = 0
                read.mapping_quality = 60
                read.cigarstring = "60M"
                read.is_reverse = i < 7
            out.write(read)
    pysam.index(str(path))
    info = read_qc(path, contaminant_fasta=marker, limit=3)
    assert info["nonhuman_reads"] == 0 and info["unplaced_marker_matches"] == {"test_spike": 1}
    p = run(
        tumor_bam=path, variants=[Variant("1", 20, "C", "G")], contaminant_fasta=marker, output_dir=tmp_path / "out"
    )
    assert p.qc["snv_bias"]["chr1:20:C:G"]["flags"] == ["one_strand"]
    assert p.relative_depth[0]["depth_ratio"] == 1.0
    assert "one_strand" in (tmp_path / "out/mutations.tsv").read_text()


def test_mnv_indels_soft_clipping_and_umis(tmp_path):
    from flyby.reads import read_bias_qc

    pysam = pytest.importorskip("pysam")
    path = tmp_path / "indels.bam"
    with pysam.AlignmentFile(str(path), "wb", header={"SQ": [{"SN": "1", "LN": 500}]}) as out:
        for i, (pos, cigar, seq) in enumerate(
            [
                (0, "4M2I8M", "AAAACG" + "A" * 8),
                (20, "4M2D8M", "A" * 12),
                (40, "12M", "AAATT" + "A" * 7),
                (60, "4M1I1D8M", "AAACT" + "A" * 8),
            ]
            + [(80, "40M", "A" * 40)] * 6
            + [(99, "10S21M", "G" * 10 + "T" + "A" * 20)] * 5
        ):
            read = pysam.AlignedSegment()
            read.reference_id = 0
            read.reference_start = pos
            read.query_name = f"r{i}"
            read.query_sequence = seq
            read.query_qualities = [35] * len(seq)
            read.mapping_quality = 50
            read.cigarstring = cigar
            read.flag = 16 if i in (4, 5, 6) else 0
            read.set_tag("CB", "barcode")
            read.set_tag("UB", "A" if i < 10 else "T")
            out.write(read)
    with pytest.raises(ValueError, match="samtools index"):
        pileup_counts(path, [Variant("1", 100, "A", "T")])
    pysam.index(str(path))
    sites = [
        Variant("1", p, r, a)
        for p, r, a in [(4, "A", "ACG"), (24, "AAA", "A"), (44, "AA", "TT"), (64, "AA", "CT"), (100, "A", "T")]
    ]
    obs = pileup_counts(path, sites)["bulk"]
    assert [obs[v.mutation_id] for v in sites] == [(1, 1)] * 4 + [(11, 5)]
    assert pileup_counts(path, sites, by_cell=True)["barcode"][sites[-1].mutation_id] == (2, 1)
    assert "read_ends" in read_bias_qc(path, sites)[sites[-1].mutation_id]["flags"]


def test_bgz_nextera_and_unmatched_capture(tmp_path):
    import gzip

    pytest.importorskip("pysam")
    fastq = tmp_path / "adapter.fastq.bgz"
    with gzip.open(fastq, "wt") as f:
        f.write("@r\n" + "A" * 40 + "CTGTCTCTTATA\n+\n" + "I" * 52 + "\n")
    assert read_qc(fastq)["adapter_reads"] == 1
    path = bam(tmp_path / "tumor.bam", ["A" * 60] * 3)
    targets = tmp_path / "targets.bed"
    targets.write_text("1\t2\t48\n")
    p = run(tumor_bam=path, assay="wes", targets=targets, infer_hla=False)
    assert not p.cn and p.relative_depth[0]["depth_ratio"] == 1


def test_germline_x_baf_swap_and_gc(tmp_path):
    from flyby.reads import depth_from_bams, germline_evidence

    pysam = pytest.importorskip("pysam")
    normal = bam(tmp_path / "n.bam", ["A" * 60] * 10 + ["TTT" + "A" * 57] * 10, chrom="X")
    tumor = bam(tmp_path / "t.bam", ["T" * 6 + "A" * 54] * 20, chrom="X")
    ref = tmp_path / "reference.fa"
    ref.write_text(">X\n" + "AC" * 30 + "\n")
    pysam.faidx(str(ref))
    bins = depth_from_bams(tumor, normal, reference_filename=ref)
    assert bins[0].gc_fraction == 0.5
    sites = tmp_path / "x.vcf"
    sites.write_text(
        "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n"
        + "".join(f"X\t{i}\t.\tA\tT\t.\tPASS\t.\n" for i in range(1, 7))
    )
    measured, stats = germline_evidence(bins, sites, normal, tumor)
    assert measured[0].minor_baf == 0 and stats["tumor"]["opposite"] == 3
    p = run(tumor_bam=tumor, normal_bam=normal, depth_bins=bins, germline_vcf=sites, purity=0.6, infer_hla=False)
    from flyby import purity_evidence

    assert purity_evidence(p)["estimates"][0]["qc"]["status"] == "fail"


def test_rna_bam_only_cli_and_screen_preserve_provisional_counts(tmp_path):
    import json

    import flyby
    from flyby.cli import main

    b = bam(tmp_path / "rna.bam", [A] * 25 + [B] * 5, chrom="6", start=29942001)
    refs = tmp_path / "refs.fa"
    refs.write_text(f">HLA-A*01:01\n{A}\n>HLA-A*02:01\n{B}\n")
    args = ["--rna-bam", str(b), "--hla-fasta", str(refs), "--backend", "numpy"]
    out = tmp_path / "rna.json"
    assert main(["rna", *args, "-o", str(out)]) == 0
    ctx = json.loads(out.read_text())
    assert ctx["read_qc"]["primary_reads"] == 30
    assert ctx["hla_rna_counts"] == {}
    assert sorted(ctx["provisional_hla_rna_counts"].values()) == [5, 25]
    screen = tmp_path / "screen.yaml"
    assert main(["screen", *args, "-o", str(screen)]) == 0
    result = flyby.run(screen_result=flyby.load_screen_yaml(screen), expression_tpm={"B2M": 4})
    assert len(result.hla_immune.alleles) == 2 and all(a.inferred for a in result.hla_immune.alleles)
    assert not any("Add gene TPM" in w for w in result.warnings)
    assert sorted(a.rna_reads for a in result.hla_immune.alleles) == [5, 25]
    assert all(a["status"] == "unresolvable" for a in result.hla_immune.to_vaxrank_mhc_allele_status()["alleles"])
    untyped = flyby.screen(rna_bam=b, infer_hla=False)
    assert untyped.rna_context.gene_tpm == {}
    assert "Bulk RNA expression unavailable" in flyby.summary_markdown(flyby.run(screen_result=untyped))
    with pytest.raises(ValueError, match="same file"):
        flyby.run(tumor_bam=b, rna_bam=b)


def test_overlap_removal_must_follow_primary_and_mapq_filters(tmp_path):
    """A discarded mate must never absorb the base quality of a usable primary alignment."""
    pysam = pytest.importorskip("pysam")
    path = tmp_path / "split.bam"
    with pysam.AlignmentFile(str(path), "wb", header={"SQ": [{"SN": "1", "LN": 500}]}) as out:
        for mate in (0, 1):
            for i in range(30):
                read = pysam.AlignedSegment()
                read.query_name = f"fragment{i}"
                read.query_sequence = "T" * 50
                read.query_qualities = [35] * 50
                read.flag = 147 if mate else (99 | 2048 if i < 10 else 99)
                read.reference_id = read.next_reference_id = 0
                read.reference_start = 10 * mate
                read.next_reference_start = 10 * (1 - mate)
                read.template_length = -60 if mate else 60
                read.cigarstring = "50M"
                read.mapping_quality = 0 if not mate and 10 <= i < 20 else 60
                out.write(read)
    pysam.index(str(path))
    # Ten split pairs, ten low-MAPQ mates and ten ordinary overlapping pairs.
    assert pileup_counts(path, [Variant("1", 25, "A", "T")])["bulk"]["chr1:25:A:T"] == (30, 30)


def test_cell_hla_batches_keep_their_own_barcodes(tmp_path):
    from flyby.hla_typing import cell_allele_counts

    path = bam(
        tmp_path / "batches.bam",
        [A] * 4096 + [B] * 2,
        chrom="chr6",
        start=29_942_010,
        barcodes=["first"] * 4096 + ["last"] * 2,
    )
    counts = cell_allele_counts(path, PANEL, {"first", "last"}, genome_build="GRCh38", backend="numpy")
    assert counts == {"first": {"HLA-A*01:01": 4096, "HLA-A*02:01": 0}, "last": {"HLA-A*01:01": 0, "HLA-A*02:01": 2}}


def test_precounted_alleles_skip_only_covered_alignments(tmp_path, monkeypatch):
    from flyby import pipeline

    def unexpected(*args, **kwargs):
        pytest.fail("redundant HLA pass")

    monkeypatch.setattr(pipeline, "hla_from_alignments", unexpected)
    path = bam(tmp_path / "tumor.bam", [A], start=29_942_010, chrom="chr6")
    p = run(tumor_bam=path, scan_depth=False, hla_dna_counts={"A*01:01": 8, "A*02:01": 25})
    assert [a.dna_reads for a in p.hla_immune.alleles] == [8, 25]


def test_ipd_headers_and_samtools_with_unprefixed_and_alt_contigs(tmp_path, monkeypatch):
    from types import SimpleNamespace

    from flyby import hla, load_hla_panel

    panel = tmp_path / "ipd.fa"
    panel.write_text(f">HLA:HLA00001 A*01:01:01:01 {len(A)} bp\n{A}\n")
    assert load_hla_panel(panel, ["A*01:01"]) == {"HLA-A*01:01": A}
    regions = []

    def unavailable(*args):
        raise ImportError

    def samtools(args, **kwargs):
        assert args[:2] == ["samtools", "view"] and "-T" in args
        if "-H" in args:
            return SimpleNamespace(stdout="@SQ\tSN:6\tLN:35000000\n@SQ\tSN:chr6_GL000250v2_alt\tLN:50000\n")
        regions.append(args[-1])
        return SimpleNamespace(stdout="r\t0\t6\t100\t30\t60M\t*\t0\t0\t" + A + "\t*\n")

    monkeypatch.setattr(hla, "alignment", unavailable)
    monkeypatch.setattr(hla.subprocess, "run", samtools)
    assert list(hla.iter_bam_region_sequences("x.cram", "chr6:100-120", reference_filename="ref.fa")) == [A, A]
    assert regions == ["6:100-120", "chr6_GL000250v2_alt"]


def test_three_alleles_in_a_cluster_keep_counts_without_a_split():
    data = small_matrix()
    counts = {"A*01:01": 500, "A*02:01": 450, "A*03:01": 1}
    rows = profile_cells(data, hla={data.cells[0]: counts}).alleles
    assert len(rows) == 3 and sum(row["count"] for row in rows) == 951
    assert all(row["fraction"] is None for row in rows)
