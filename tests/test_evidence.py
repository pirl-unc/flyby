"""Tests of partial evidence, QC, missingness, and downstream contracts."""

import csv
import json
from pathlib import Path

import pytest
import yaml

from flyby import DepthBin, Variant, estimate_purity, mutation_table, profile_hla, read_variants, run, screen
from flyby.cli import main

HEADER = "##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO"


def test_minimal_vcf_does_not_invent_fractions(tmp_path):
    vcf = tmp_path / "sites.vcf"
    vcf.write_text(HEADER + "\n15\t44711500\t.\tA\tT\t.\tPASS\t.\n1\t15\t.\tC\tT\t.\tbad\t.\n")
    out = tmp_path / "out"
    assert main(["run", "--somatic-vcf", str(vcf), "-o", str(out)]) == 0
    result = yaml.safe_load((out / "tumor_state.yaml").read_text())
    assert result["n_mutations"] == 1 and result["cn"] is None and result["purity"]["estimate"] is None
    assert not (out / "clonality.tsv").exists()
    row = next(csv.DictReader((out / "mutations.tsv").read_text().splitlines(), delimiter="\t"))
    assert row["fit_status"] == "no_allele_fraction" and row["ccf"] == ""
    b2m = next(g for g in result["hla_immune"]["immune_genes"] if g["gene"] == "B2M")
    assert b2m["somatic_variants"] and not b2m["disrupted"]


def test_rna_alone_tracks_measured_zero_separately(tmp_path):
    expr = {"HLA-B": 10, "HLA-A": 0, "B2M": 1500, "TAP1": 0.2, "TAP2": 25, "JAK1": 2}
    profile = run(expression_tpm=expr, output_dir=tmp_path)
    assert profile.cn is None and profile.purity.estimate is None
    genes = {g.gene: g for g in profile.hla_immune.immune_genes}
    assert genes["B2M"].expression == "high_in_panel"
    assert genes["HLA-A"].expression == "undetected" and not genes["HLA-A"].disrupted
    assert genes["HLA-C"].expression == "unassessed"
    assert genes["TAP1"].expression == "low"
    assert "B2M" in (tmp_path / "summary.md").read_text()
    assert not (tmp_path / "cn_segments.tsv").exists()
    assert run(screen_result=screen(expression_tpm=expr)).hla_immune.immune_genes == profile.hla_immune.immune_genes


def test_annotated_multiallelic_and_rna_evidence(tmp_path):
    vcf = tmp_path / "calls.vcf"
    vcf.write_text(
        HEADER + "\tFORMAT\tNORMAL\tTUMOR\n"
        "15\t44711510\t.\tA\tT,G\t.\tPASS\tANN=T|stop_gained|HIGH|B2M,G|synonymous_variant|LOW|B2M"
        "\tAD\t50,0,0\t20,15,5\n"
    )
    rna = tmp_path / "rna.vcf"
    rna.write_text(HEADER + "\tFORMAT\tRNA\n15\t44711510\t.\tA\tT\t.\tPASS\t.\tAD\t10,4\n")
    p = run(coding_vcf=vcf, rna_vcf=rna, purity=0.8, backend="numpy")
    assert [v.vaf for v in p.mutations] == [15 / 40, 5 / 40]
    assert p.clonality.coding_variants_included == 2
    b2m = next(g for g in p.hla_immune.immune_genes if g.gene == "B2M")
    assert b2m.potential_loss_of_function == b2m.expressed_variants == ("chr15:44711510:A:T",)
    assert b2m.disrupted
    assert p.mutations[1].rna_alt is None


def test_ambiguous_vcf_and_invalid_inputs_fail(tmp_path):
    vcf = tmp_path / "ambig.vcf"
    vcf.write_text(HEADER + "\tFORMAT\tN1\tT1\n1\t10\t.\tT\tC\t.\tPASS\t.\tAD\t20,0\t10,10\n")
    with pytest.raises(ValueError, match="Ambiguous"):
        list(read_variants(vcf))
    assert next(iter(read_variants(vcf, tumor_sample="T1"))).normal_alt is None
    assert next(iter(read_variants(vcf, tumor_sample="T1", normal_sample="N1"))).normal_alt == 0
    with pytest.raises(FileNotFoundError):
        run(somatic_vcf=tmp_path / "absent")
    with pytest.raises(ValueError):
        run()
    with pytest.raises(ValueError):
        run(expression_tpm={"B2M": float("nan")})
    with pytest.raises(ValueError):
        run(depth_bins=[DepthBin("1", 1, 11, 20, 30), DepthBin("1", 10, 11, 30, 30)])
    with pytest.raises(ValueError):
        run(screen_result=screen(patient_id="A", expression_tpm={"B2M": 10}), patient_id="B")


def test_all_pass_variants_including_indels_and_conditional_ccf(tmp_path):
    variants = [Variant("1", n + 10, "A", "G", 100, 30) for n in range(12)]
    variants.extend([Variant("1", 2, "CT", "C", 100, 10), Variant("1", 3, "C", "CAT", vaf=0.2)])
    p = run(variants=variants, output_dir=tmp_path, backend="numpy")
    assert p.purity.estimate == pytest.approx(0.6)
    assert p.purity.method == "diploid_vaf" and len(p.clonality.variants) == 13
    row = list(mutation_table(p))[-1]
    assert row["ccf"] is None and row["ccf_single_copy"] == pytest.approx(2 / 3, abs=0.001)
    assert row["ccf_sensitivity_low"] < row["ccf_single_copy"] < row["ccf_sensitivity_high"]
    q = run(variants=variants, max_clonality_variants=4, backend="numpy")
    assert len(q.clonality.variants) == 4 and len(q.mutations) == 14
    assert sum(r["fit_status"] == "outside_fit_budget" for r in mutation_table(q)) == 9


def test_wes_and_ffpe_widen_purity_sensitivity():
    variants = [Variant("1", i + 1, "C", "T", 100, 25) for i in range(12)]
    a, b, c = (
        estimate_purity(variants),
        estimate_purity(variants, assay="wes"),
        estimate_purity(variants, assay="wes", preservation="ffpe"),
    )
    assert c.lower < b.lower < a.lower < a.upper < b.upper < c.upper
    assert estimate_purity(variants[:3]).estimate is None


def test_normal_support_and_possible_carryover():
    variants = [Variant("1", n + 1, "C", "T", 100, 35, normal_depth=100, normal_alt=2) for n in range(10)]
    variants.append(Variant("1", 21, "C", "T", 100, 45, normal_depth=100, normal_alt=49))
    p = run(variants=variants, preservation="ffpe", backend="numpy")
    assert p.qc["trace_normal_sites"] == 10 and p.qc["strong_normal_support"] == 1
    assert p.qc["normal_to_tumor_signal_ratio"] == pytest.approx(2 / 35, abs=0.0001)
    assert any("carryover" in w for w in p.warnings)
    assert any("fixation" in w for w in p.warnings)
    assert list(mutation_table(p))[-1]["fit_status"] == "normal_support"


def test_flat_matched_coverage_without_somatic_signals():
    bins = [DepthBin(str(i), j * 1000, (j + 1) * 1000, 30, 30, minor_baf=0.5) for i in range(1, 7) for j in range(10)]
    p = run(depth_bins=bins, backend="numpy")
    assert p.purity.estimate is None and not p.cn.purity_identifiable
    assert p.qc["sample_assessment"] == "no_clear_tumor_signal"
    assert run(depth_bins=bins[:2], backend="numpy").qc["sample_assessment"] == "insufficient_evidence"


def test_allele_imbalance_requires_evidence_for_both_alleles():
    a, b = "HLA-A*01:01", "HLA-A*02:01"
    for counts in ({a: 100}, {a: 1, b: 0}, {}):
        h = profile_hla([a, b], dna_counts=counts)
        assert all(x.status == "unassessed" for x in h.alleles)
    h = profile_hla([a, b], dna_counts={a: 90, b: 10}, normal_dna_counts={a: 90, b: 10}, rna_counts={a: 30, b: 10})
    assert h.alleles[1].status == "intact"
    assert h.alleles[1].rna_fraction == 0.25


def test_sibling_contracts(tmp_path: Path):
    variants = [Variant("1", n + 1, "A", "G", 100, 30) for n in range(12)]
    p = run(
        variants=variants,
        hla_rna_counts={"A*01:01": 30, "A*02:01": 10},
        expression_tpm={"B2M": 10},
        backend="numpy",
        output_dir=tmp_path,
    )
    purity = json.loads((tmp_path / "purity_evidence.json").read_text())
    assert purity["estimates"][0]["point_estimate"] == p.purity.estimate
    mhc = json.loads((tmp_path / "mhc_allele_status.json").read_text())
    assert mhc["alleles"][1]["bulk_rna_allele_ratio"] == 0.25
    assert mhc["apm"]["genes"][0]["gene"] == "B2M"
    vax = pytest.importorskip("vaxrank.mhc_allele_status")
    assert vax.load_mhc_allele_status(tmp_path / "mhc_allele_status.json").alleles[1].bulk_rna_allele_ratio == 0.25
    clone = pytest.importorskip("vaxrank.clonality")
    gen = clone.load_canonical_clonality_table(tmp_path / "clonality.tsv")["chr1:1:A:G"].genomic
    assert gen.dna_ccf == pytest.approx(p.clonality.variants[0].cellular_prevalence)
    mag = pytest.importorskip("magnetar.purity")
    assert mag.load_purity_evidence_record(tmp_path / "purity_evidence.json").estimates[0].point_estimate == 0.6


def test_normal_supported_stop_and_missing_allele_are_not_somatic_loss():
    variant = Variant(
        "15", 44711510, "A", "T", 40, 20, normal_depth=60, normal_alt=30, effects=(("B2M", "stop_gained"),)
    )
    result = profile_hla(["A*01:01", "A*02:01"], dna_counts={"A*01:01": 80}, variants=[variant])
    gene = next(g for g in result.immune_genes if g.gene == "B2M")
    assert "normal_support" in gene.summary and not gene.disrupted
    assert all(a.dna_fraction is None and "dna_frac" not in a.evidence_note for a in result.alleles)


def test_low_positive_tpm_never_rounds_to_absence(tmp_path):
    run(expression_tpm={"B2M": 0.00009, "TAP1": 0.03, "TAP2": 0}, output_dir=tmp_path)
    with (tmp_path / "immune_genes.tsv").open() as f:
        rows = {row["gene"]: row for row in csv.DictReader(f, delimiter="\t")}
    for gene, value in (("B2M", 0.00009), ("TAP1", 0.03)):
        assert rows[gene]["expression"] == "low"
        assert float(rows[gene]["rna_tpm"]) == float(rows[gene]["summary"].removeprefix("tpm=")) == value
    assert rows["TAP2"]["expression"] == "undetected"
