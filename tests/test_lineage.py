"""Marker interpretation and typed RNA counts across the Python and CLI paths."""

import json
from dataclasses import replace

import pytest

import flyby
from flyby.cli import main
from flyby.report import summary_markdown

MEL = dict.fromkeys(("MLANA", "PMEL", "TYR", "DCT", "MITF", "SOX10", "TYRP1"), 63)
B1, B2 = "HLA-B*08:01", "HLA-B*40:02"


def test_lineage_independent_of_hint_and_saved_screen(tmp_path):
    expected = flyby.estimate_lineage(MEL)
    assert (expected["leading_panel"], expected["status"]) == ("MELANOCYTIC", "limited")
    assert expected["evidence"][0]["score"] == 6
    path = tmp_path / "screen.yaml"
    flyby.screen(expression_tpm=MEL, rna_mode="markers", cancer_type_hint="BRCA", output_yaml=path)
    saved = flyby.load_screen_yaml(path)
    assert saved.rna_context.lineage == expected
    assert saved.rna_context.inferred_cancer_type is None
    profile = flyby.run(screen_result=saved, output_dir=tmp_path / "out")
    assert profile.rna_context.lineage == expected
    assert "MLANA" in (tmp_path / "out" / "lineage.tsv").read_text()
    summary = (tmp_path / "out" / "summary.md").read_text()
    assert "melanocytic" in summary and "Supplied cancer type BRCA" in summary


def test_marker_screen_abstains_and_reports_mixed_evidence():
    for sample in (
        {"MLANA": 500, "PMEL": 10},
        dict.fromkeys(MEL, 0) | {"TYR": 4000},
        MEL | {f"g{i}": 63 for i in range(200)},
    ):
        result = flyby.estimate_lineage(sample)
        assert result["status"] == "unresolved" and result["type_hint"] is None
    neural = dict.fromkeys(("GFAP", "OLIG2", "S100B", "SOX2", "OLIG1", "GLI3", "BCAN", "AQP4"), 63)
    result = flyby.estimate_lineage(MEL | neural)
    assert result["status"] == "mixed" and result["leading_panel"] is None
    assert result["type_hint"] is None


def test_basal_program_does_not_imply_lung_origin():
    expr = dict(VIM=3000, COL1A1=28, COL1A2=250, COL3A1=6, PDGFRB=0, KRT5=500, KRT6A=79, TP63=3)
    result = flyby.estimate_lineage(expr | {f"g{i}": 0 for i in range(200)})
    assert result["type_hint"] is None
    assert "SQUAMOUS_PROGRAM" in {r["panel"] for r in result["evidence"]}
    if result["source"] == "pirlygenes":
        assert result["leading_panel"] == "MESENCHYMAL"


def test_allelic_read_support_is_distinct_from_gene_expression():
    profile = flyby.run(
        expression_tpm={"HLA-A": 333, "HLA-B": 132.7, "HLA-C": 0},
        typed_alleles=["A*01:01", B1, B2],
        hla_rna_counts={"A*01:01": 50, B1: 30, B2: 10},
    )
    hla = flyby.hla_expression(profile)
    assert hla["HLA-A"]["shares"] == {}
    assert hla["HLA-B"] == dict(tpm=132.7, counts={B1: 30, B2: 10}, shares={B1: 0.75, B2: 0.25}, status="measured")
    assert hla["HLA-C"]["tpm"] == 0 and hla["HLA-C"]["shares"] == {}
    assert "| HLA-B | 132.7 |" in summary_markdown(profile)
    inferred = flyby.profile_hla([B1, B2], rna_counts={B1: 30, B2: 10}, inferred=True)
    provisional = flyby.hla_expression(replace(profile, hla_immune=inferred))["HLA-B"]
    assert provisional["status"] == "provisional typing" and not provisional["shares"]
    dna_only = flyby.run(typed_alleles=[B1, B2], hla_dna_counts={B1: 10, B2: 40})
    assert "Allele-specific RNA" not in summary_markdown(dna_only)


@pytest.mark.parametrize(
    "counts,status",
    [
        ({B1: 40}, "missing counts"),
        ({B1: 21, B2: 0}, "insufficient reads"),
        ({B1: 25, B2: 0}, "measured"),
    ],
)
def test_allele_summary_respects_missing_counts_and_minimum(counts, status):
    p = flyby.run(typed_alleles=[B1, B2], hla_rna_counts=counts, min_allele_reads=25)
    row = flyby.hla_expression(p)["HLA-B"]
    assert row["tpm"] is None and row["status"] == status
    if status != "measured":
        assert "rna frac=" not in summary_markdown(p)
    assert row["shares"] == ({B1: 1, B2: 0} if status == "measured" else {})


def test_rna_json_includes_lineage_and_hla_b(tmp_path):
    expr = tmp_path / "expr.tsv"
    expr.write_text("gene\ttpm\nMLANA\t6\nPMEL\t4\nTYR\t3\nHLA-B\t11\n")
    reads = tmp_path / "counts.json"
    reads.write_text(json.dumps({B1: 10, B2: 30}))
    output = tmp_path / "rna.json"
    assert (
        main(
            [
                "rna",
                "--expression-tpm",
                str(expr),
                "--rna-mode",
                "markers",
                "--hla-rna-counts",
                str(reads),
                "-o",
                str(output),
            ]
        )
        == 0
    )
    data = json.loads(output.read_text())
    assert data["lineage"]["leading_panel"] == "MELANOCYTIC"
    assert data["hla_expression"]["HLA-B"]["shares"][B2] == 0.75
    assert data["hla_expression"]["HLA-A"]["tpm"] is None


def test_library_reversals_withhold_only_discordant_gene(tmp_path):
    c1, c2 = "HLA-C*03:04", "HLA-C*07:06"
    counts = {"short": {c1: 15, c2: 85, B1: 10, B2: 90}, "long": {c1: 73, c2: 27, B1: 30, B2: 70}}
    src = tmp_path / "counts.json"
    src.write_text(json.dumps(counts))
    saved = tmp_path / "screen.yaml"
    assert main(["screen", "--hla-rna-counts", str(src), "-o", str(saved)]) == 0
    profile = flyby.run(screen_result=flyby.load_screen_yaml(saved), output_dir=tmp_path / "out")
    levels = flyby.hla_expression(profile)
    assert levels["HLA-C"]["status"] == "discordant libraries"
    assert not levels["HLA-C"]["shares"]
    assert levels["HLA-B"]["shares"] == {B1: 0.2, B2: 0.8}
    assert profile.qc["hla_rna_conflicts"] == ["HLA-C"]
    assert all(
        a.rna_fraction is None and a.status == "unassessed" for a in profile.hla_immune.alleles if a.gene == "HLA-C"
    )
    assert "discordant libraries" in summary_markdown(profile)
    assert "short\tHLA-C*03:04\t15\t0.15" in (tmp_path / "out" / "hla_rna_libraries.tsv").read_text()
    with pytest.raises(ValueError, match="integer"):
        flyby.run(hla_rna_counts={"short": {c1: -1}})
    with pytest.raises(ValueError, match="libraries"):
        flyby.run(hla_rna_counts={"short": {c1: 1}, c2: 20})


def test_partial_libraries_do_not_create_a_pair():
    profile = flyby.run(hla_rna_counts={"x": {B1: 40}, "y": {B2: 90}})
    assert flyby.hla_expression(profile)["HLA-B"]["status"] == "missing counts"
