"""RNA measurements must survive the same workflows in the shell and in Python."""

import csv
import gzip
import json

import pytest

import flyby
from flyby import rna
from flyby.cli import main

HEADER = "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\t"


def test_kallisto_and_marker_mode(tmp_path, monkeypatch):
    def unexpected(*args):
        pytest.fail("marker mode loaded reference decomposition")

    monkeypatch.setattr(rna, "decompose_rna", unexpected)
    path = tmp_path / "gene_abundance.tsv.gz"
    with gzip.open(path, "wt") as f:
        f.write(
            "\ufeffgene\tgene_name\tabundance\tcounts\tlength\n"
            "ENSG00000166710\tB2M\t3.4\t50\t100\n"
            "ENSG00000166710\tb2m\t2\t80\t100\n"
            "ENSG00000206503\tHLA-A\t0\t0\t10\n"
        )
    out = tmp_path / "profile"
    assert (
        main(["run", "--expression-tpm", str(path), "--rna-mode", "markers", "--rna-min-genes", "1", "-o", str(out)])
        == 0
    )
    p = flyby.run(expression_tpm=path, rna_mode="markers", rna_min_genes=1)
    assert p.rna_context.gene_tpm == {"B2M": 3.4, "HLA-A": 0}
    assert p.rna_context.rna_purity_estimate is p.purity.estimate is None
    report = (out / "summary.md").read_text()
    assert "RNA only" in report and "Undetected RNA · HLA-A" in report
    assert "Marker scores only" in report and "Somatic variants" not in report
    assert flyby.contextualize_rna({"b2m": 5, "B2M": 0}).gene_tpm == {"B2M": 5}


@pytest.mark.parametrize(
    "data, message",
    [
        ("gene,counts\nB2M,8", "TPM"),
        ("gene,abundance\nB2M,8", "TPM"),
        ("gene,tpm\nB2M,NaN", "Invalid TPM"),
        ("gene,tpm\nB2M,-1\nB2M,2", "Invalid TPM"),
        ("gene,tpm\n", "No gene-level"),
        ("gene,tpm,tpm\nB2M,1,2", "single TPM"),
        ("gene_id,tpm\nENST000012.1,1", "transcript"),
        ("gene,tpm,sample\nB2M,1,s1\nB2M,4,s2", "Multiple samples"),
    ],
)
def test_bad_tables_are_actionable(tmp_path, capsys, data, message):
    table = tmp_path / "table.csv"
    table.write_text(data)
    with pytest.raises(SystemExit) as error:
        main(["rna", "--expression-tpm", str(table)])
    assert error.value.code == 2
    stderr = capsys.readouterr().err
    assert message in stderr and "Traceback" not in stderr


def test_ensembl_offline_index(tmp_path):
    pytest.importorskip("pirlygenes")
    f = tmp_path / "tpm.tsv"
    f.write_text("gene_id\tchrom\tcounts\ttpm\nENSG00000166710.21\tchr15\t15\t9.5\n")
    assert flyby.load_expression_tpm(f) == {"B2M": 9.5}
    assert flyby.run(expression_tpm={"ENSG00000166710": 1}).rna_context.gene_tpm == {"B2M": 1}


def test_base_install_keeps_mixed_table(monkeypatch):
    monkeypatch.setattr(rna, "_gene_symbols", lambda: {})
    with pytest.raises(ValueError, match="Install"):
        flyby.contextualize_rna({"ENSG00000166710": 3})
    ctx = flyby.contextualize_rna({"ENSG00000166710": 1, "TAP1": 2})
    assert ctx.gene_tpm["TAP1"] == 2
    assert "unmapped" in " ".join(ctx.warnings)


def test_hint_recomputes_only_rna_estimate_and_keeps_counts(tmp_path, monkeypatch):
    def decompose(tpm, hint, min_genes):
        return {
            "estimate": 0.8 if hint else 0.5,
            "purity_range": (0.4, 0.9),
            "background_fractions": {"immune": 0.1},
            "residual_fraction": 0.9,
            "warnings": () if hint else ("old model warning",),
        }

    monkeypatch.setattr(rna, "decompose_rna", decompose)
    s = flyby.screen(
        expression_tpm={"B2M": 40, "KRT5": 20, "TP63": 30},
        rna_min_genes=1,
        hla_rna_counts={"A*01:01": 23, "A*02:01": 8},
        sample_id="core",
        genome_build="GRCh37",
    )
    assert s.rna_context.rna_purity_estimate == 0.5
    p = flyby.run(screen_result=s, cancer_type_hint="BRCA", rna_min_genes=1, output_dir=tmp_path)
    assert p.genome_build == "GRCh37" and p.sample_id == "core"
    assert p.rna_context.rna_purity_estimate == 0.8 and p.purity.estimate is None
    assert p.rna_context.inferred_cancer_type is None
    assert sum(p.rna_context.hla_rna_counts.values()) == 31
    report = (tmp_path / "summary.md").read_text()
    assert "40%-90%" in report and "low confidence" in report
    assert "BRCA" in report and "old model warning" not in report
    with pytest.raises(ValueError, match="sample IDs"):
        flyby.run(screen_result=s, sample_id="other")


def test_rna_vcf_before_dna(tmp_path):
    f = tmp_path / "rna.vcf"
    f.write_text(
        HEADER + "s1\ts2\n"
        "15\t44711510\t.\tA\tT,G\t.\tPASS\t.\tAD\t4,0,0\t8,4,0\n"
        "1\t100\t.\tA\tC\t.\tPASS\t.\tGT\t0/0\t0/1\n"
    )
    args = ["--rna-vcf", str(f), "--rna-sample", "s2"]
    screen = tmp_path / "screen.yaml"
    assert main(["screen", *args, "--sample-id", "biopsy", "-o", str(screen)]) == 0
    result = tmp_path / "rna.json"
    assert main(["rna", *args, "-o", str(result)]) == 0
    data = json.loads(result.read_text())
    assert data["variant_counts"] == {"chr15:44711510:A:T": [12, 4], "chr15:44711510:A:G": [12, 0]}
    assert "lacked counts" in " ".join(data["warnings"])
    profile = flyby.run(rna_vcf=f, rna_sample="s2", output_dir=tmp_path / "rna")
    assert not profile.mutations and not (tmp_path / "rna/mutations.tsv").exists()
    assert profile.clonality is None and profile.purity.estimate is None
    assert (tmp_path / "rna/rna_variants.tsv").is_file()
    dna = [flyby.Variant("15", 44711510, "A", alt) for alt in ("T", "G", "C")]
    profile = flyby.run(screen_result=flyby.load_screen_yaml(screen), variants=dna, output_dir=tmp_path / "joint")
    assert profile.sample_id == "biopsy"
    assert [v.rna_alt for v in profile.mutations] == [4, 0, None]
    assert profile.qc["rna_support"] == {"dna_sites": 3, "covered": 2, "with_alt": 1}
    with (tmp_path / "joint/rna_variants.tsv").open() as table:
        rows = list(csv.DictReader(table, delimiter="\t"))
    assert [r["rna_alt"] for r in rows] == ["4", "0"]
    assert all(r["in_dna_calls"] == "True" for r in rows)
    assert "2 of 3 DNA sites" in flyby.summary_markdown(profile)
    with pytest.raises(ValueError, match="distinct"):
        flyby.run(rna_vcf=f, somatic_vcf=f, rna_sample="s2", tumor_sample="s2")
    with pytest.raises(ValueError, match="bulk tumor RNA TPM"):
        flyby.run(rna_vcf=f, rna_sample="s2", background_tpm={"B2M": 20})


def test_compressed_rna_and_screen_documents(tmp_path):
    screen = tmp_path / "sample.yaml.gz"
    expr = "examples/expression.tsv"
    assert main(["screen", "--expression-tpm", expr, "-o", str(screen)]) == 0
    profile = flyby.load_screen_yaml(screen)
    assert profile.rna_context.gene_tpm["B2M"] == 280
    rna_json = tmp_path / "sample.json.gz"
    assert main(["rna", "--screen-yaml", str(screen), "-o", str(rna_json)]) == 0
    with gzip.open(rna_json, "rt") as f:
        assert json.load(f)["gene_tpm"] == profile.rna_context.gene_tpm
    api = tmp_path / "api.yaml.gz"
    flyby.screen(expression_tpm=expr, output_yaml=api)
    assert flyby.load_screen_yaml(api) == profile
