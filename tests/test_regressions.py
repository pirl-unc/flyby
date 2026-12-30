"""Cross-module regression cases from the public Flyby audit."""

import gzip
import json
from dataclasses import replace

import numpy as np
import pytest

import flyby
from flyby import DepthBin, Variant, run
from flyby.cli import main
from flyby.clonality import select_rows
from flyby.cn import extract_vcf_ad_vaf, vaf_block_loss
from flyby.hla import alignment_regions, encode_kmers_2bit, hla_region
from flyby.models import ClonalityRow, HlaAlleleCall, HlaImmuneResult, Purity, TumorProfile
from flyby.singlecell import load_cell_evidence, load_cells
from flyby.variants import merge_variants

HEADER = "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\t"


def test_ont_counts_and_merge_preserve_pairs(tmp_path):
    path = tmp_path / "paired.vcf.bgz"
    with gzip.open(path, "wt") as f:
        f.write(HEADER + "COLO829\n1\t12\t.\ta\tt\t.\tPASS\t.\tDP:AF:AD:NAF:NDP:NAD\t19:0.2105:0,4:0.0303:33:0,1\n")
    (v,) = flyby.read_variants(path)
    assert v.mutation_id == "chr1:12:A:T" and v.vaf == 4 / 19 and v.normal_vaf == 1 / 33
    (merged,) = merge_variants([Variant("chr1", 12, "a", "t", normal_depth=1, rna_depth=10, rna_alt=4), v])
    assert merged.normal_depth == 33 and merged.rna_alt == 4
    with pytest.raises(ValueError, match="Invalid VAF"):
        extract_vcf_ad_vaf(["AF"], ["1.3"])


def test_vep_minimized_multiallelic_indels_and_blank_column(tmp_path):
    path = tmp_path / "vep.vcf"
    path.write_text(
        '##INFO=<ID=CSQ,Number=.,Type=String,Description="Format: Allele|Consequence|SYMBOL">\n'
        + HEADER
        + "tumor\tnormal\n1\t3\t.\tAT\tA,ATG\t.\tPASS\t"
        "CSQ=-|frameshift_variant|B2M,G|inframe_insertion|TAP1\tAD\t11,4,5\t\n"
    )
    a, b = flyby.read_variants(path)
    assert a.effects == (("B2M", "frameshift_variant"),) and b.effects == (("TAP1", "inframe_insertion"),)
    assert a.coding and b.coding and a.depth == 20
    with pytest.raises(ValueError, match="Available samples"):
        list(flyby.read_variants(path, tumor_sample="bogus"))


def test_paired_low_fraction_indels_and_ffpe():
    calls = [Variant("1", i, "C", "CT", 100, 4, normal_depth=100, normal_alt=0) for i in range(1, 8)]
    p = run(variants=calls, backend="numpy")
    assert p.qc["sample_assessment"] == "possible_tumor_signal"
    assert not any("fixation" in w for w in run(typed_alleles=["A*01:01"], preservation="ffpe").warnings)


def test_normal_y_sparse_noise_and_shifted_ploidy():
    bins = [DepthBin(str(i + 1), 0, 100, 40 if i < 2 else 80, 40) for i in range(3)]
    bins += [DepthBin("X", 4000000, 4100000, 40, 40)]
    bins += [DepthBin("Y", 4000000 + i * 100, 4000100 + i * 100, 10, 20 if i < 2 else 0) for i in range(12)]
    result = flyby.profile_cn(bins, min_purity=1, purity_grid_points=1, backend="numpy")
    assert result.inferred_sex == "XX"
    assert result.purity_range is None and result.ploidy == pytest.approx(8 / 3, abs=0.001)
    assert result.median_cn_scale == 2
    with pytest.raises(ValueError):
        flyby.profile_cn(bins, rna_purity_prior=2)
    with pytest.raises(ValueError):
        flyby.is_par_interval("X", 0, 20, "hg38")


def test_phased_depth_and_major_ceiling():
    b = DepthBin("6", 0, 200, 30, 30, h1_depth=9, h2_depth=1, n_het_snps=10)
    result = flyby.profile_cn([b], backend="numpy")
    assert result.segments[0].minor_baf == 0.1
    loss = vaf_block_loss([0.0], [0.4], np.array([0.4, 0.8]), np.array([2.0]), [0.5])
    assert loss[0, 0] > loss[1, 0] == 0
    p = run(variants=[Variant("1", 1, "A", "C", 1000, 390)], purity=0.4)
    assert next(flyby.mutation_table(p))["fit_status"] == "vaf_cn_conflict"


def test_sv_paired_counts_long_span_and_standalone_commands(tmp_path):
    path = tmp_path / "sv.vcf"
    path.write_text(HEADER + "normal\ttumor\n6\t1\ts\tN\t<DEL>\t.\tPASS\tEND=40000000\tPR:SR\t20,0:5,0\t10,4:5,1\n")
    (sv,) = flyby.parse_sv_vcf(path)
    assert (sv.support_reads, sv.vaf, sv.normal_support, sv.normal_vaf) == (5, 0.25, 0, 0)
    p = run(sv_vcf=path, genome_build="GRCh37")
    assert "HLA-A" in p.annotated_svs[0].affected_genes
    assert "paired_structural_variants" in p.qc["signals"]
    assert main(["sv", "--sv-vcf", str(path), "--quiet", "-o", str(tmp_path / "sv.tsv")]) == 0
    assert "cn_consistent" in (tmp_path / "sv.tsv").read_text()
    path.write_text(HEADER + "T\n1\t3\t.\tN\t<DEL>\t.\tPASS\tEND=10\tDP:AF:AD:NDP:NAF:NAD\t25:0.2:5:40:0:0\n")
    (event,) = flyby.parse_sv_vcf(path)
    assert event.support_reads == 5 and event.vaf == 0.2 and event.normal_support == 0


def test_mixed_samples_selection_and_summary():
    rows = [ClonalityRow(m, s, 60, 40, 2, 1, 1, 0.8, True) for m, s in (("a", "X"), ("a", "Y"), ("b", "Y"))]
    assert select_rows(rows, 1) == tuple(rows[:2])
    fit = flyby.fit_clonality(rows, num_clusters=1, num_restarts=1, backend="numpy")
    assert len(fit.variants) == 3 and np.isfinite(fit.elbo)
    with pytest.raises(ValueError, match="Duplicate"):
        flyby.fit_clonality(rows + rows[:1], backend="numpy")
    hla = HlaImmuneResult(tuple(HlaAlleleCall("A*01:01", "HLA-A", s) for s in ("sv_disrupted_dna", "mutated_dna")))
    p = TumorProfile("P", "GRCh38", None, hla, fit, purity=Purity(0.6, 0.3))
    summary = flyby.summary_markdown(p)
    assert "2 variants in 1 CCF" in summary and "X · Cluster" in summary and "Y · Cluster" in summary
    assert flyby.purity_evidence(p)["estimates"][0]["qc"]["status"] == "pass"
    assert flyby.purity_evidence(replace(p, warnings=("review",)))["estimates"][0]["qc"]["status"] == "warn"


def test_hla_synonymous_unmeasured_and_custom_locus(tmp_path):
    bed = tmp_path / "genes.bed"
    bed.write_text("1\t0\t10\tHLA-A\n1\t10\t20\tCUSTOM\n")
    dna = {"A*01:01": 25, "A*02:01": 20}
    profile = run(
        gene_bed=bed,
        hla_dna_counts=dna,
        variants=[Variant("1", 5, "C", "A", effects=(("HLA-A", "synonymous_variant"),)), Variant("1", 11, "C", "A")],
    )
    assert all(a.status == "intact" and a.rna_reads is None for a in profile.hla_immune.alleles)
    assert next(g for g in profile.hla_immune.immune_genes if g.gene == "CUSTOM").somatic_variants
    assert alignment_regions(["6", "chr6_GL000250v2_alt"], "chr6:10-50") == ["6:10-50", "chr6_GL000250v2_alt"]
    assert hla_region("HLA-DRB1", "GRCh37") != hla_region("HLA-B", "GRCh37")
    counts = tmp_path / "counts.json"
    counts.write_text(json.dumps(dna))
    assert main(["hla", "--hla-dna-counts", str(counts), "-o", str(tmp_path / "hla.json")]) == 0
    assert json.loads((tmp_path / "hla.json").read_text())["alleles"][0]["status"] == "retained"


@pytest.mark.parametrize("k", [1, 3, 16, 21, 31])
def test_long_sequence_parity(k):
    seq = "ACGTTGcATNN" + "TCAGAGACtaGCCGTT" * 70
    expected = [code for i in range(len(seq) - k + 1) for code in encode_kmers_2bit(seq[i : i + k], k)]
    assert encode_kmers_2bit(seq, k) == expected


def test_cli_roundtrip_and_validation(tmp_path, capsys):
    bins = tmp_path / "bins.json"
    bins.write_text(json.dumps([DepthBin("1", 0, 100, 30, 30).to_dict()]))
    stage = tmp_path / "screen.yml"
    assert main(["screen", "--genome-build", "GRCh37", "--depth-bins", str(bins), "-o", str(stage)]) == 0
    res = flyby.load_screen_yaml(stage)
    assert not res.cn_preliminary.purity_identifiable
    assert main(["integrate", "--screen-yaml", str(stage), "-o", str(tmp_path / "out")]) == 0
    assert main(["cn", "--cn-bins", str(bins), "-o", str(tmp_path / "cn.tsv")]) == 0
    assert (
        main(
            [
                "clone",
                "--somatic-vcf",
                "examples/somatic.vcf",
                "--purity",
                "0.6",
                "--backend",
                "numpy",
                "--quiet",
                "-o",
                str(tmp_path / "fit.tsv"),
            ]
        )
        == 0
    )
    assert main(["qc", "--depth-bins", str(bins), "-o", str(tmp_path / "qc.json")]) == 0
    assert "subclonal_cn" in (tmp_path / "cn.tsv").read_text()
    with pytest.raises(SystemExit):
        main(["rna", "--expression-tsv", str(tmp_path / "missing")])
    assert "Traceback" not in capsys.readouterr().err
    with pytest.raises(ValueError, match="empty output"):
        run(somatic_vcf="missing", output_dir=tmp_path)


def test_cell_tsv_sparse_and_broad_shifts(tmp_path):
    path = tmp_path / "cells.tsv.gz"
    genes = [f"G{i}" for i in range(12)]
    with gzip.open(path, "wt") as f:
        f.write("cell\tcluster\t" + "\t".join(genes) + "\n")
        for i in range(15):
            cluster = ["control", "a", "b"][i // 5]
            f.write(f"c{i}\t{cluster}\t" + "\t".join(map(str, [4] * 12 if i < 5 else [10] * 6 + [1] * 6)) + "\n\n")
    data = load_cells(path)
    data = replace(data, positions={g: ("1", i + 1) for i, g in enumerate(genes)})
    p = flyby.profile_cells(data, reference_cluster="control", window_genes=3)
    assert p.candidates == ("a", "b") and any(m["cluster"] == "control" for m in p.markers)
    assert main(["cells", "--cells", str(path), "--tumor-cluster", "a", "-o", str(tmp_path / "cells")]) == 0
    assert "candidate_tumor_cluster" in json.loads((tmp_path / "cells/qc.json").read_text())["signals"]
    sparse = pytest.importorskip("scipy.sparse")
    assert (
        flyby.profile_cells(
            replace(data, counts=sparse.coo_matrix(data.counts)), reference_cluster="control", window_genes=3
        ).candidates
        == p.candidates
    )


def test_cell_evidence(tmp_path):
    path = tmp_path / "evidence.tsv"
    path.write_text("cell\tmutation_id\tdepth\talt_count\nc1\t1:10:t:g\t5\t3\n")
    assert load_cell_evidence(path)[0]["c1"] == {"chr1:10:T:G": (5, 3)}
    path.write_text("cell\tmutation_id\tallele\nc1\tfoo\tA*01:01\n")
    with pytest.raises(ValueError):
        load_cell_evidence(path)


def test_h5ad_raw_layer(tmp_path):
    ad = pytest.importorskip("anndata")
    x = ad.AnnData(np.array([[0.1, 0.2], [0.3, 0.4]]))
    x.layers["counts"] = np.ones((2, 2))
    x.obs["groups"] = ["A", "B"]
    path = tmp_path / "test.H5AD"
    x.write_h5ad(path)
    with pytest.raises(ValueError, match="raw integer"):
        load_cells(path)
    assert load_cells(path, layer="counts", cluster_col="groups").clusters == ["A", "B"]


def test_rna_stromal_and_provenance(tmp_path, monkeypatch):
    from flyby import rna

    path = tmp_path / "rna.csv.gz"
    with gzip.open(path, "wt") as f:
        f.write("\nGene,TPM\n\nCOL1A1,5\nOTHER,10\n")
    monkeypatch.setattr(rna, "marker_panels", lambda: {"Fibroblast": ["COL1A1"], "T_cell": ["CD3D"]})
    expr = flyby.contextualize_rna(path)
    assert expr.stromal_score and expr.immune_infiltration_score is None and expr.gene_tpm["OTHER"] == 10
    with pytest.raises(ValueError):
        run(expression_tpm=path, background_tpm={"a": float("nan")})
    pytest.importorskip("trufflepig.common")
    result = flyby.contextualize_rna({f"UNMATCHED{i}": 1 for i in range(220)})
    assert result.source != "trufflepig" and result.warnings


def test_new_rna_preserves_allele_evidence_and_weak_priors(monkeypatch):
    from flyby import rna

    monkeypatch.setattr(rna, "decompose_rna", lambda *args: dict(estimate=0.5, purity_range=(0.1, 0.9), warnings=()))
    original = flyby.RnaContextResult(hla_rna_counts={"A*01:01": 20, "A*02:01": 30})
    p = run(expression_tpm={"B2M": 2}, rna_context=original, rna_min_genes=1)
    assert p.rna_context.rna_purity_confidence == "low"
    assert sum(a.rna_reads for a in p.hla_immune.alleles) == 50
    assert p.rna_context.gene_tpm["B2M"] == 2


def test_class_ii_panel_and_incomplete_sv_fields(tmp_path):
    panel = tmp_path / "panel.fa"
    panel.write_text(">A*01:01\nAAGCT\n>DRB1*01:01\nCATAC\n")
    assert len(flyby.load_hla_panel(panel)) == 1
    assert "HLA-DRB1*01:01" in flyby.load_hla_panel(panel, include_class_ii=True)
    path = tmp_path / "bad.vcf"
    path.write_text("1\t1\tS\tN\t<DEL>\t.\tPASS\tEND=20\n")
    with pytest.raises(ValueError, match="#CHROM"):
        flyby.parse_sv_vcf(path)
    path.write_text(HEADER + "T\n1\t1\tS\tN\t<DEL>\t.\tPASS\tEND=20\tAD\t10,4,6\n")
    (event,) = flyby.parse_sv_vcf(path)
    assert event.support_reads == 4 and event.vaf == 0.2
    events = [replace(event, pos1=i * 100 + 1, pos2=i * 100 + 30, sv_id=str(i)) for i in range(5)]
    assert all(a.event_class == "clustered_breakpoints" for a in flyby.annotate_svs(events))


def test_reusable_screen_reassesses_tumor_identity(tmp_path):
    path = tmp_path / "screen.yaml"
    assert main(["screen", "--expression-tpm", "examples/expression.tsv", "-o", str(path)]) == 0
    profile = run(screen_result=flyby.load_screen_yaml(path), somatic_vcf="examples/somatic.vcf", backend="numpy")
    assert profile.qc["sample_assessment"] == "possible_tumor_signal"
    assert not any("Tumor identity unresolved" in w for w in profile.warnings)


def test_fit_disabled_does_not_imply_exclusion():
    p = run(variants=[Variant("1", 2, "T", "C", 40, 12)], purity=0.6, fit_mutations=False)
    assert next(flyby.mutation_table(p))["fit_status"] == "fit_disabled"
