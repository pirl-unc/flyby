"""Cross-assay regression tests for sample identity, missing evidence and reproducible calls."""

import random

import numpy as np
import pytest

import flyby as f
from flyby.reads import candidate_cell_snvs


def vcf(path, samples, rows):
    header = "#CHROM POS ID REF ALT QUAL FILTER INFO" + (" FORMAT " + samples if samples else "")
    path.write_text("##fileformat=VCFv4.2\n" + "".join(row.replace(" ", "\t") + "\n" for row in [header, *rows]))
    return path


def apm(profile, gene):
    rows = profile.hla_immune.to_vaxrank_mhc_allele_status()["apm"]["genes"]
    return next((row["dna_status"] for row in rows if row["gene"] == gene), "unknown")


def test_transcript_only_allele_cannot_disrupt_dna(tmp_path):
    path = vcf(
        tmp_path / "mixed.vcf",
        "T N R",
        ["15 44711491 . A C . PASS GENE=B2M;EFFECT=stop_gained GT:AD 0/0:40,0 0/0:40,0 0/1:10,20"],
    )
    p = f.run(somatic_vcf=path, rna_vcf=path, tumor_sample="T", normal_sample="N", rna_sample="R")
    assert p.rna_context.variant_counts["chr15:44711491:A:C"] == (30, 20)
    assert not p.mutations
    assert apm(p, "B2M") != "disrupted"


def test_shared_vcf_requires_distinct_resolved_roles(tmp_path):
    path = vcf(tmp_path / "pair.vcf", "T Normal", ["1 1 . C A . PASS . GT:AD 0/1:20,20 0/0:40,0"])
    with pytest.raises(ValueError, match="distinct"):
        f.run(somatic_vcf=path, rna_vcf=path, tumor_sample="T", rna_sample="Normal")


@pytest.mark.parametrize("n", [0, 5])
def test_identical_allelic_dropout_in_control_does_not_call_tumor_loss(n):
    counts = {"B*08:01": n, "B*40:02": 100 - n}
    p = f.run(typed_alleles=list(counts), hla_dna_counts=counts, normal_hla_dna_counts=counts)
    assert all(a["status"] == "unknown" for a in p.hla_immune.to_vaxrank_mhc_allele_status()["alleles"])
    assert all("unreliable_normal_allele_balance" in a.evidence_note for a in p.hla_immune.alleles)
    balanced = dict.fromkeys(counts, 50)
    tumor = f.run(typed_alleles=list(counts), hla_dna_counts=counts, normal_hla_dna_counts=balanced)
    assert tumor.hla_immune.alleles[0].status == "lost_dna"


def test_zero_weight_prior_cannot_change_gene_dosage():
    bins = [f.DepthBin("15", 44630000 + i * 10000, 44640000 + i * 10000, 30 if i < 8 else 15, 30) for i in range(11)]

    def state(prior):
        p = f.run(depth_bins=bins, rna_purity_prior=prior, rna_purity_weight=0, backend="numpy")
        assert p.cn.rna_purity_prior is None
        return p.cn.segments[-1].cn_total, apm(p, "B2M")

    assert state(None) == state(0.6)


def test_one_point_search_cannot_resolve_a_flat_genome():
    bins = [f.DepthBin("1", 0, 100, 30, 30)]
    with pytest.raises(ValueError, match="grid points"):
        f.run(depth_bins=bins, purity_grid_points=1, backend="numpy")
    p = f.run(depth_bins=bins, purity=0.7, backend="numpy")
    assert p.purity.method == "supplied" and p.purity.estimate == 0.7
    assert p.cn.purity_range is None


def test_unrelated_rna_cannot_shift_dna_vaf_or_purity(tmp_path):
    dna = vcf(tmp_path / "dna.vcf", "T", [f"1 {i} . C T . PASS . DP:AF 15:0.16" for i in range(1, 11)])
    rna = vcf(tmp_path / "rna.vcf", "R", ["2 21 . A C . PASS . GT:AD 0/1:10,20"])

    def measurement(**kwargs):
        p = f.run(somatic_vcf=dna, fit_mutations=False, **kwargs)
        return p.mutations[0].vaf, p.purity.estimate

    assert measurement() == measurement(rna_vcf=rna) == (0.16, 0.32)


def test_sex_override_applies_without_cn():
    p = f.run(variants=[f.Variant("X", 10000000, "A", "G", 100, 30)], purity=0.7, inferred_sex="XY", backend="numpy")
    row = next(f.mutation_table(p))
    assert (row["normal_cn"], row["fit_status"]) == (1, "fitted")


def test_depth_only_duplicate_cannot_erase_alt_counts():
    calls = [f.Variant("1", 100, "A", "G", 20, 5), f.Variant("1", 100, "A", "G", 100, coding=True)]
    (v,) = f.run(variants=calls).mutations
    assert (v.depth, v.alt_count, v.vaf, v.coding) == (20, 5, 0.25, True)


def test_reciprocal_bnd_mates_count_once_in_cluster(tmp_path):
    path = vcf(
        tmp_path / "mates.vcf",
        "",
        [
            "1 100 a A A]2:100] . PASS SVTYPE=BND;MATEID=b;SUPPORT=9",
            "1 200 c A A]3:200] . PASS SVTYPE=BND;MATEID=d;SUPPORT=9",
            "2 100 b A A]1:100] . PASS SVTYPE=BND;MATEID=a;SUPPORT=9",
            "3 200 d A A]1:200] . PASS SVTYPE=BND;MATEID=c;SUPPORT=9",
        ],
    )
    events = f.parse_sv_vcf(path)
    assert [e.sv_id for e in events] == ["a", "c", "b", "d"]
    assert not any(a.cluster_id for a in f.annotate_svs(events))
    two_more = [f.SvEvent(str(i), "chr1", i, "chr4", i, "BND") for i in (300, 400)]
    labels = {a.cluster_id for a in f.annotate_svs([*events, *two_more])}
    assert len(labels) == 1 and None not in labels


def alignment(path, records, ref=None):
    pysam = pytest.importorskip("pysam")
    header = {
        "HD": {"SO": "coordinate", "VN": "1.6"},
        "SQ": [{"SN": "chr1", "LN": 200}, {"SN": "decoy", "LN": 80}],
    }
    with pysam.AlignmentFile(
        str(path), "wc" if path.suffix == ".cram" else "wb", header=header, reference_filename=str(ref) if ref else None
    ) as out:
        for i, (chrom, seq, cell) in enumerate(records):
            r = pysam.AlignedSegment()
            r.query_name = f"read{i}"
            r.query_sequence = seq
            r.query_qualities = [40] * len(seq)
            if chrom is None:
                r.flag = 4
            else:
                r.reference_id = chrom
                r.reference_start = 0
                r.mapping_quality = 60
                r.cigarstring = f"{len(seq)}M"
            if cell:
                r.set_tag("CB", cell)
                r.set_tag("UB", "AACCTT")
            out.write(r)
    pysam.index(str(path))
    return path


def test_cram_qc_checks_tail_and_decoys(tmp_path):
    pysam = pytest.importorskip("pysam")
    seq = "".join(random.Random(33).choices("ACGT", k=80))
    ref = tmp_path / "ref.fa"
    markers = tmp_path / "markers.fa"
    ref.write_text(">chr1\n" + "A" * 200 + "\n>decoy\n" + seq + "\n")
    markers.write_text(">synthetic\n" + seq + "\n")
    pysam.faidx(str(ref))

    def detected(ext):
        path = alignment(tmp_path / ("reads." + ext), [(0, "A" * 80, None), (1, seq, None), (None, seq, None)], ref)
        q = f.read_qc(
            path, nonhuman_contigs={"decoy": "synthetic"}, contaminant_fasta=markers, reference_filename=ref, limit=1
        )
        return q["index_totals"].get("nonhuman_contigs", {}).get("decoy"), q["unplaced_marker_matches"]

    assert detected("bam") == (1, {"synthetic": 1})
    assert detected("cram") == (1, {"synthetic": 1})


def test_cell_candidate_is_invariant_to_umi_read_order(tmp_path):
    cells = [f"c{i}" for i in range(6)]
    matrix = f.CellData(np.ones((6, 2), dtype=int), cells, ["B2M", "CD3D"], ["A"] * 3 + ["B"] * 3)
    snv = f.Variant("1", 16, "A", "G")

    def nomination(order):
        records = [
            (0, "A" * 15 + base + "A" * 64, cell) for cell in cells for base in (order if cell in cells[:3] else "A")
        ]
        path = alignment(tmp_path / (order + ".bam"), records)
        obs = f.pileup_counts(path, [snv], by_cell=True)
        return f.profile_cells(matrix, variants=obs, known_sites=[snv.mutation_id]).candidate

    assert nomination("AG") is nomination("GA") is None
    assert nomination("AGG") == nomination("GGA") == "A"


def test_insertion_anchor_at_end_does_not_prove_reference(tmp_path):
    path = alignment(tmp_path / "end.bam", [(0, "A" * 80, None)])
    site = f.Variant("1", 80, "A", "AT")
    counts = f.pileup_counts(path, [site]).get("bulk", {})
    assert counts.get(site.mutation_id, (0, 0)) == (0, 0)
    covered = f.Variant("1", 79, "A", "AT")
    assert f.pileup_counts(path, [covered])["bulk"][covered.mutation_id] == (1, 0)


def test_shared_vcf_selects_somatic_alts_and_preserves_rna_observations(tmp_path):
    path = vcf(
        tmp_path / "joint.vcf",
        "T Normal RNA",
        [
            "1 1 . A C,G . PASS . GT:AD 0|2:20,0,5 0/0:25,0,0 0/1:5,20,0",
            "1 2 . A C . PASS . AD 12,3 15,0 0,0",
            "1 3 . A G . PASS . GT 0/1 0/0 0/0",
            "1 4 . A T . PASS . AD 15,0 15,0 4,10",
            "1 5 . A T . PASS . GT ./. 0/0 0/1",
        ],
    )
    p = f.run(coding_vcf=path, rna_vcf=path, tumor_sample="T", rna_sample="RNA")
    assert [(v.pos, v.alt, v.rna_alt) for v in p.mutations] == [(1, "G", 0), (2, "C", 0), (3, "G", None)]
    assert p.mutations[0].normal_depth == 25
    assert p.rna_context.variant_counts["chr1:1:A:C"] == (25, 20)
    assert p.rna_context.variant_counts["chr1:4:A:T"] == (14, 10)


def test_discovery_uses_same_molecule_rule_as_pileups(tmp_path):
    pysam = pytest.importorskip("pysam")
    ref = tmp_path / "ref.fa"
    ref.write_text(">chr1\n" + "A" * 200 + "\n")
    pysam.faidx(str(ref))
    cells = [f"cell{n}" for n in range(7)]
    snv = f.Variant("1", 16, "A", "G")
    records = [
        (0, "A" * 15 + base + "A" * 64, cell)
        for cell, bases in zip(cells, ["AGG", "GGA", "GG", "AG", "A", "A", "A"], strict=True)
        for base in bases
    ]
    path = alignment(tmp_path / "discovery.bam", records)
    expected = {cell: {snv.mutation_id: (1, int(i < 3))} for i, cell in enumerate(cells) if i != 3}
    assert candidate_cell_snvs(path, ref, set(cells)) == expected
    assert f.pileup_counts(path, [snv], by_cell=True) == expected
    raw = f.pileup_counts(path, [snv], by_cell=True, deduplicate_umis=False)
    assert raw["cell3"][snv.mutation_id] == (2, 1)


def test_only_measured_zero_suppresses_a_sites_only_consequence():
    effect = (("B2M", "stop_gained"),)
    for counts, expected in [({}, "disrupted"), ({"depth": 20, "alt_count": 0}, "unknown"), ({"vaf": 0}, "unknown")]:
        v = f.Variant("15", 44711491, "A", "C", effects=effect, **counts)
        p = f.run(variants=[v])
        assert p.mutations == (v,)
        assert apm(p, "B2M") == expected


def test_new_tumor_pileup_replaces_unmeasured_counts(tmp_path):
    from flyby.reads import supplement_counts

    site = f.Variant("1", 16, "A", "G", vaf=0.2)
    seq = "A" * 15 + "G" + "A" * 64
    path = alignment(tmp_path / "tumor.bam", [(0, seq, None), (0, "A" * 80, None)])
    (v,) = supplement_counts([site], path, None, None)
    assert (v.depth, v.alt_count, v.vaf) == (2, 1, 0.5)


def test_variant_only_karyotype_across_workflows(tmp_path):
    path = vcf(tmp_path / "chrX.vcf", "tumor", ["X 10000000 . A G . PASS . AD 70,30"])
    for sex, expected in [("XY", 1), ("XX", 2)]:
        rows, _, _ = f.build_clonality_rows(path, purity=0.7, inferred_sex=sex)
        assert rows[0].normal_cn == expected
    assert not f.build_clonality_rows(path, purity=0.7)[0]
