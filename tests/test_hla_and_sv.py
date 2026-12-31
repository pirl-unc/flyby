"""HLA species-agnostic parsing, Parakeet FrozenHashTable 21-mer parity, pirlygenes sets, and SV-CN reconciliation."""

from __future__ import annotations

from pathlib import Path

from flyby import (
    CopyNumberResult,
    CopyNumberSegment,
    SvEvent,
    annotate_svs,
    count_allele_reads_from_sequences,
    curated_immune_escape_genes,
    normalize_allele,
    parse_sv_vcf,
    profile_hla,
)


def test_mhcgnomes_species_agnostic_allele_normalization():
    allele, gene = normalize_allele("HLA-A*01:01:01:01")
    assert allele == "HLA-A*01:01"
    assert gene == "HLA-A"

    mouse_a, mouse_g = normalize_allele("H2-Kb")
    assert mouse_a == "H2-K*b"
    assert mouse_g == "H2-K"


def test_parakeet_frozen_hash_table_21mer_parity():
    # Two alleles sharing a common prefix/suffix with a 1-bp SNP in the middle.
    prefix = "ACGTACGTACGTTTGCAACGTACGT"
    suffix = "TTGGCCAATTGGCCAATTCGATCGA"
    seq_b08 = prefix + "A" + suffix
    seq_b40 = prefix + "G" + suffix
    allele_seqs = {"HLA-B*08:01": seq_b08, "HLA-B*40:02": seq_b40}

    # Include forward reads, reverse-complement reads, and an ambiguous prefix-only read.
    def revcomp(s: str) -> str:
        return s.translate(str.maketrans("ACGT", "TGCA"))[::-1]

    reads = [
        seq_b08[10:45],
        revcomp(seq_b08[12:48]),
        seq_b40[10:45],
        seq_b40[8:42],
        revcomp(seq_b40[15:46]),
        prefix,  # identical in both alleles -> must NOT be counted!
    ]

    counts_py, backend_py = count_allele_reads_from_sequences(reads, allele_seqs, k=21, backend="numpy")
    counts_auto, backend_auto = count_allele_reads_from_sequences(reads, allele_seqs, k=21, backend="auto")

    assert backend_py == "python"
    assert counts_py == {"HLA-B*08:01": 2, "HLA-B*40:02": 3}
    assert counts_auto == counts_py
    assert backend_auto in ("python", "numpy") or backend_auto.startswith("parakeet:")


def test_sv_cn_reconciliation_catches_focal_pten_del_in_loh_and_hla_sv(tmp_path: Path):
    cn = CopyNumberResult(
        purity=0.95,
        ploidy=3.0,
        wgd=True,
        inferred_sex="XY",
        segments=(
            CopyNumberSegment(
                chrom="chr6",
                start=0,
                end=50_000_000,
                cn_major=2,
                cn_minor=2,
                cn_total=4,
                log2_ratio=0.4,
                minor_baf=0.45,
                loh=False,
            ),
            CopyNumberSegment(
                chrom="chr10",
                start=70_000_000,
                end=120_000_000,
                cn_major=2,
                cn_minor=0,
                cn_total=2,
                log2_ratio=-0.5,
                minor_baf=0.02,
                loh=True,
            ),
            CopyNumberSegment(
                chrom="chr15",
                start=20_000_000,
                end=70_000_000,
                cn_major=2,
                cn_minor=0,
                cn_total=2,
                log2_ratio=-0.5,
                minor_baf=0.02,
                loh=True,
            ),
        ),
    )

    sv_vcf = tmp_path / "sv.vcf"
    sv_vcf.write_text(
        "\n".join(
            [
                "##fileformat=VCFv4.2",
                "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tTUMOR",
                # Canonical 12 kb focal PTEN deletion inside chr10q 2+0 LOH!
                "chr10\t87940542\tPTEN_DEL\tN\t<DEL>\t.\tPASS\tSVTYPE=DEL;END=87952583;SUPPORT=28;VAF=0.92\tGT:DV:DR\t1/1:28:2",
                # Focal HLA-B deletion on chr6p!
                "chr6\t31354000\tHLAB_DEL\tN\t<DEL>\t.\tPASS\tSVTYPE=DEL;END=31356500;SUPPORT=18;VAF=0.45\tGT:DV:DR\t0/1:18:22",
            ]
        )
        + "\n",
        encoding="utf-8",
    )

    events = parse_sv_vcf(sv_vcf)
    assert len(events) == 2

    out_sv = tmp_path / "sv_annotations.tsv"
    annotated = annotate_svs(events, cn, genome_build="GRCh38", output_tsv=out_sv)
    assert out_sv.is_file()

    pten_sv = next(a for a in annotated if a.event.sv_id == "PTEN_DEL")
    assert "PTEN" in pten_sv.affected_genes
    assert pten_sv.junction_copy_number is not None and pten_sv.junction_copy_number >= 1.5
    assert pten_sv.immune_impact == "immune_locus_del:PTEN"

    hla_sv = next(a for a in annotated if a.event.sv_id == "HLAB_DEL")
    assert "HLA-B" in hla_sv.affected_genes
    assert hla_sv.immune_impact == "hla_locus_disruption:HLA-B"

    # Now integrate into profile_hla: HLA-B has an unphased SV, PTEN gets deletion_in_loh_phase_unknown,
    # and heterozygous HLA-C without DNA/RNA counts stays strictly 'unassessed'.
    hla_res = profile_hla(
        ["HLA-A*01:01", "HLA-B*08:01", "HLA-B*40:02", "HLA-C*03:04", "HLA-C*07:06"],
        cn_result=cn,
        dna_counts={"HLA-A*01:01": 400, "HLA-B*08:01": 210, "HLA-B*40:02": 195},
        annotated_svs=annotated,
        gene_tpm={"HLA-A": 250.0, "B2M": 1500.0, "PTEN": 1.2},
        output_json=tmp_path / "mhc_allele_status.json",
    )

    by_allele = {a.allele: a for a in hla_res.alleles}
    assert by_allele["HLA-A*01:01"].status == "intact"
    assert by_allele["HLA-B*08:01"].status == "unassessed"
    assert by_allele["HLA-B*08:01"].disrupting_svs == ("DEL:HLAB_DEL",)
    assert by_allele["HLA-C*03:04"].status == "unassessed"
    assert by_allele["HLA-C*07:06"].status == "unassessed"

    by_gene = {g.gene: g for g in hla_res.immune_genes}
    assert "B2M" in curated_immune_escape_genes()
    assert by_gene["PTEN"].disrupted is True
    assert "deletion_in_loh_phase_unknown" in by_gene["PTEN"].summary
    assert by_gene["B2M"].loh is True


def test_complex_chromothripsis_clustering():
    cn = CopyNumberResult(
        purity=0.90,
        ploidy=2.0,
        wgd=False,
        inferred_sex="XX",
        segments=(
            CopyNumberSegment(
                chrom="chr3", start=0, end=20_000_000, cn_major=2, cn_minor=1, cn_total=3, log2_ratio=0.5
            ),
            CopyNumberSegment(
                chrom="chr3", start=20_000_000, end=40_000_000, cn_major=1, cn_minor=0, cn_total=1, log2_ratio=-0.9
            ),
        ),
    )
    events = [
        SvEvent(
            sv_id=f"S{i}",
            chrom1="chr3",
            pos1=18_000_000 + i * 400_000,
            chrom2="chr3",
            pos2=22_000_000 + i * 300_000,
            svtype="INV",
            vaf=0.4,
            support_reads=15,
        )
        for i in range(5)
    ]
    annotated = annotate_svs(events, cn)
    assert all(a.event_class == "chromothripsis_candidate" for a in annotated)
    assert len({a.cluster_id for a in annotated}) == 1


def test_breakend_groups_use_both_ends_and_require_distinct_events():
    events = [SvEvent(str(i), f"chr{i + 1}", 10, "chr8", i * 100 + 100, "BND") for i in range(4)]
    annotations = annotate_svs(events)
    assert all(a.event_class == "clustered_breakpoints" for a in annotations)
    assert len({a.cluster_id for a in annotations}) == 1
    pairs = [SvEvent(str(i), "chr8", i * 100 + 1, "chr8", i * 100 + 10, "DEL") for i in range(2)]
    assert all(a.cluster_id is None for a in annotate_svs(pairs))
