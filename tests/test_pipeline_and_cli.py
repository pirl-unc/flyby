"""Two-stage screen -> integrate pipeline and CLI smoke tests."""

from __future__ import annotations

import json
from pathlib import Path

from ponder import contextualize_rna, integrate, screen
from ponder.cli import main

FIXTURE_CN = Path(__file__).parent / "fixtures" / "real_melanoma_shard_cn_bins.json"


def test_two_stage_screen_then_integrate_end_to_end(tmp_path: Path):
    # Step 1: fast DNA + RNA screen (zero somatic VCF required!)
    expr = {
        "MLANA": 650.0,
        "PMEL": 920.0,
        "TYR": 410.0,
        "SOX10": 180.0,
        "MITF": 150.0,
        "DCT": 220.0,
        "HLA-A": 420.0,
        "HLA-B": 310.0,
        "HLA-C": 290.0,
        "B2M": 1680.0,
        "TAP1": 65.0,
        "PTPRC": 0.1,
        "CD3D": 0.0,
        "CD8A": 0.0,
        "COL1A1": 0.2,
        "FAP": 0.0,
    }
    screen_yaml = tmp_path / "screen.yaml"
    st1 = screen(
        patient_id="P001",
        depth_bins=FIXTURE_CN,
        expression_tpm=expr,
        output_yaml=screen_yaml,
    )
    assert screen_yaml.is_file()
    assert st1.cn_preliminary is not None
    assert st1.cn_preliminary.inferred_sex == "XY"
    assert st1.rna_context is not None
    assert st1.rna_context.inferred_cancer_type == "SKCM"
    assert st1.rna_context.is_cell_line_like is True

    # Step 2: integrate once somatic SNVs/indels + SVs arrive
    somatic_vcf = tmp_path / "somatic.vcf"
    vcf_rows = [
        "##fileformat=VCFv4.2",
        "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tTUMOR",
    ]
    for i in range(30):
        vcf_rows.append(f"chr6\t{10_000_000 + i * 50_000}\t.\tA\tG\t.\tPASS\t.\tGT:AD:DP\t0/1:30,30:60")
    for i in range(15):
        vcf_rows.append(f"chr7\t{140_000_000 + i * 20_000}\t.\tC\tT\t.\tPASS\t.\tGT:AD:DP\t0/1:50,10:60")
    somatic_vcf.write_text("\n".join(vcf_rows) + "\n", encoding="utf-8")

    out_dir = tmp_path / "ponder_out"
    profile = integrate(
        depth_bins=FIXTURE_CN,
        patient_id="P001",
        somatic_vcf=somatic_vcf,
        coding_vcf=somatic_vcf,
        typed_alleles=["HLA-A*01:01", "HLA-B*08:01", "HLA-B*40:02"],
        hla_dna_counts={"HLA-A*01:01": 500, "HLA-B*08:01": 240, "HLA-B*40:02": 260},
        hla_rna_counts={"HLA-A*01:01": 600, "HLA-B*08:01": 300, "HLA-B*40:02": 320},
        screen_result=st1,
        output_dir=out_dir,
    )

    assert profile.cn.somatic_vaf_anchored is True
    assert profile.clonality is not None
    assert profile.clonality.coding_variants_included == 45
    assert all(a.status == "intact" for a in profile.hla_immune.alleles)

    # All Vaxrank-ready artifacts written cleanly.
    for fname in (
        "cn_segments.tsv",
        "clonality.tsv",
        "mhc_allele_status.json",
        "purity_evidence.json",
        "tumor_state.yaml",
    ):
        assert (out_dir / fname).is_file()

    mhc_payload = json.loads((out_dir / "mhc_allele_status.json").read_text(encoding="utf-8"))
    assert mhc_payload["schema"] == "openvax.mhc_allele_status.v1"
    assert len(mhc_payload["alleles"]) == 3


def test_cli_screen_rna_and_integrate(tmp_path: Path):
    expr_tsv = tmp_path / "expr.tsv"
    expr_tsv.write_text(
        "gene_symbol\ttpm\nMLANA\t500\nPMEL\t800\nTYR\t300\nHLA-A\t400\nB2M\t1200\nPTPRC\t0.1\nCOL1A1\t0.1\n",
        encoding="utf-8",
    )

    assert main(["rna", "--expression-tsv", str(expr_tsv), "-o", str(tmp_path / "rna.json")]) == 0
    rna_out = json.loads((tmp_path / "rna.json").read_text(encoding="utf-8"))
    assert rna_out["inferred_cancer_type"] == "SKCM"

    assert (
        main(
            ["screen", "--cn-bins", str(FIXTURE_CN), "--expression-tsv", str(expr_tsv), "-o", str(tmp_path / "s.yaml")]
        )
        == 0
    )
    assert (tmp_path / "s.yaml").is_file()

    assert (
        main(["integrate", "--cn-bins", str(FIXTURE_CN), "--alleles", "HLA-A*01:01", "-o", str(tmp_path / "int_out")])
        == 0
    )
    assert (tmp_path / "int_out" / "tumor_state.yaml").is_file()
    assert contextualize_rna(expr_tsv).apm_expression_score is not None
