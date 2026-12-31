"""Deterministic reference comparisons and conservation of measured RNA."""

import json

import numpy as np
import pytest

import flyby
from flyby import references, rna, sv
from flyby.cli import main


def profiles(monkeypatch, tie=False):
    genes = [f"G{i}" for i in range(100)]
    cohort = np.zeros((100, 4))
    cohort[:20, 0] = 3
    cohort[10:50, 1] = 3
    cohort[20:, 2] = 4
    cohort[0:30, 3] = np.nan
    cohort[30:, 3] = 1
    if tie:
        cohort[:, 1] = cohort[:, 0]
    codes = ["SARC_EWS", "SARC_OS", "BRCA", "NBL"]
    monkeypatch.setattr(references, "_cohorts", lambda: (genes, codes, np.ones(100), cohort))
    return {g: 15 if i < 20 else 3 for i, g in enumerate(genes)}


def test_cohort_scores_match_scalar_cosine_and_exclude_sparse_refs(monkeypatch):
    tpm = profiles(monkeypatch)
    result = references.compare_cohorts(tpm)
    assert result["status"] == "leading"
    assert result["available"] == 4 and result["compared"] == 3
    genes, codes, baseline, refs = references._cohorts()
    for row in result["matches"]:
        x = np.maximum(0, np.log2(1 + np.array([tpm[g] for g in genes])) - baseline)
        y = refs[:, codes.index(row["cohort"])]
        cosine = np.dot(x, y) / (np.linalg.norm(x) * np.linalg.norm(y))
        assert row["similarity"] == pytest.approx(cosine, abs=0.00006)
    assert result["matches"][0]["cohort"] == "SARC_EWS"
    assert references.compare_cohorts(dict.fromkeys(tpm, 10))["status"] == "insufficient"
    assert not references.compare_cohorts({"G1": 10})["matches"]
    assert references.compare_cohorts(profiles(monkeypatch, tie=True))["status"] == "close"


def background(monkeypatch):
    # Pure immune and stromal markers, a shared gene, then an unrelated signal.
    templates = np.zeros((100, 2))
    templates[:10, 0] = 10
    templates[10:20, 1] = 10
    templates[20, :] = 100
    genes = [f"G{i}" for i in range(100)]
    monkeypatch.setattr(references, "_background", lambda: (genes, templates, templates == 10))
    monkeypatch.setattr(references, "_families", lambda: {"SARC_EWS": "sarcoma", "B_ALL": "heme-bcell"})
    return dict(zip(genes, [2] * 10 + [3] * 10 + [25, 25] + [0] * 78, strict=True))


def test_subtraction_caps_each_gene_and_protects_lineages(monkeypatch):
    expr = background(monkeypatch)
    result = references.background_fractions(expr, None, set(), 100)
    # Predicted shared expression of 50 must be capped at 25, in the same 2:3 ratio.
    assert result["background_fractions"] == pytest.approx({"immune": 0.30, "stromal": 0.45})
    assert result["residual_fraction"] == pytest.approx(0.25)
    for hint, panels, skipped in (
        ("sarc_ews", set(), "stromal"),
        ("B_ALL", set(), "immune"),
        (None, {"MESENCHYMAL"}, "stromal"),
    ):
        result = references.background_fractions(expr, hint, panels, 100)
        assert skipped not in result["background_fractions"]
        assert result["warnings"]
    with pytest.raises(ValueError, match="Both backgrounds"):
        references.background_fractions(expr, None, {"MESENCHYMAL", "HEMATOLYMPHOID"}, 100)
    with pytest.raises(ValueError, match="markers"):
        references.background_fractions({k: v for k, v in expr.items() if k != "G0"}, None, set(), 70)


def test_nnls_boundary_and_rank():
    matrix = np.array([[1, 0], [1, 1], [1, 2]], float)
    assert references._coefficients(matrix, np.array([2, 1, 0])) == pytest.approx([1, 0])
    assert references._coefficients(matrix[:, :1], np.array([2, 1, 0])) == pytest.approx([1])
    with pytest.raises(ValueError, match="Indistinguishable"):
        references._coefficients(np.ones((3, 2)), np.ones(3))


def test_auto_reports_reference_matches_without_purity_or_external_model(tmp_path, monkeypatch):
    monkeypatch.setattr(rna, "_trufflepig", lambda *_: pytest.fail("auto invoked Trufflepig"))
    monkeypatch.setattr(rna, "_lineage_panels", lambda: ("pirlygenes", []))
    background(monkeypatch)
    expr = profiles(monkeypatch)
    profile = flyby.run(expression_tpm=expr, rna_min_genes=100, output_dir=tmp_path / "report")
    ctx = profile.rna_context
    assert ctx.source == "flyby_hpa" and ctx.inferred_cancer_type == "SARC_EWS"
    assert "stromal" not in ctx.background_fractions
    assert ctx.rna_purity_estimate is None and profile.purity.estimate is None
    assert not flyby.purity_evidence(profile)["estimates"]
    assert "SARC_EWS" in (tmp_path / "report" / "rna_cohorts.tsv").read_text()
    assert "rna_cohorts.tsv" in (tmp_path / "report" / "summary.md").read_text()
    saved = tmp_path / "s.yaml"
    flyby.screen(expression_tpm=expr, rna_min_genes=100, cancer_type_hint="BRCA", output_yaml=saved)
    restored = flyby.load_screen_yaml(saved).rna_context
    assert restored.inferred_cancer_type is None
    assert restored.lineage == ctx.lineage
    tsv = tmp_path / "genes.tsv"
    tsv.write_text("gene\ttpm\n" + "".join(f"{k}\t{v}\n" for k, v in expr.items()))
    out = tmp_path / "rna.json"
    assert main(["rna", "--expression-tpm", str(tsv), "--rna-min-genes", "100", "-o", str(out)]) == 0
    assert json.loads(out.read_text())["lineage"] == ctx.lineage


def test_missing_reference_files_are_independent(monkeypatch):
    def missing(*args):
        raise FileNotFoundError("not cached")

    monkeypatch.setattr(rna, "_lineage_panels", lambda: ("pirlygenes", []))
    expr = background(monkeypatch)
    monkeypatch.setattr(references, "_cohorts", missing)
    ctx = flyby.contextualize_rna(expr, min_genes=100)
    assert ctx.lineage["references"]["status"] == "unavailable"
    assert ctx.residual_fraction == pytest.approx(0.25)
    expr = profiles(monkeypatch)
    monkeypatch.setattr(references, "_background", missing)
    ctx = flyby.contextualize_rna(expr, min_genes=100)
    assert ctx.lineage["references"]["matches"] and not ctx.background_fractions
    assert "not cached" in " ".join(ctx.warnings)


def test_known_loci_do_not_invoke_mhc_parser(monkeypatch):
    monkeypatch.setattr(sv, "is_mhc_gene_symbol", lambda _: pytest.fail("unnecessary MHC parse"))
    assert sv._is_hla_locus("HLA-B")
    assert not any(sv._is_hla_locus(g) for g in ["B2M", "TAP1", "STAT3", "PTEN"])


def test_offline_cohort_parquet_loader(tmp_path, monkeypatch):
    arrow = pytest.importorskip("pyarrow")
    parquet = pytest.importorskip("pyarrow.parquet")
    pg = pytest.importorskip("pirlygenes.load_dataset")
    markers = pg.get_data("lineage-genes")["Symbol"].drop_duplicates().tolist()[:100]
    path = tmp_path / "tpm.parquet"
    n = len(markers)
    records = {
        "Symbol": [*markers, "UNRELATED"],
        "Ensembl_Gene_ID": [f"ID{i}" for i in range(n + 1)],
        "DIPG": [12] * 20 + [1] * (n - 20) + [0],
        "SKCM": [3] * 20 + [12] * 15 + [1] * (n - 35) + [0],
        "SARC_EWS": [1] * (n + 1),
    }
    parquet.write_table(arrow.table(records), path)
    monkeypatch.setattr(references, "_local_path", lambda name: path)
    references._cohorts_source.cache_clear()
    try:
        symbols, codes, baseline, matrix = references._cohorts_source()
        assert len(symbols) == n and "UNRELATED" not in symbols
        assert codes == ["DIPG", "SKCM", "SARC_EWS"] and matrix.shape == (n, 3)
        assert np.isfinite(baseline).all()
        assert references._cohorts_source()[3] is matrix
    finally:
        references._cohorts_source.cache_clear()


def test_external_model_only_on_explicit_request(monkeypatch):
    calls = []

    def external(tpm, hint, min_genes):
        calls.append(hint)
        return {"background_fractions": {"immune": 0.2}, "estimate": 0.65, "residual_fraction": 0.8}

    monkeypatch.setattr(rna, "_trufflepig", external)
    expr = background(monkeypatch)
    flyby.contextualize_rna(expr, min_genes=100)
    assert not calls
    ctx = flyby.contextualize_rna(expr, min_genes=100, rna_mode="trufflepig", cancer_type_hint="SKCM")
    assert calls == ["SKCM"]
    assert ctx.source == "trufflepig" and ctx.rna_purity_estimate == 0.65
    assert ctx.inferred_cancer_type is None


def test_changing_mode_on_saved_screen_refits_and_preserves_evidence(monkeypatch, tmp_path):
    expr = background(monkeypatch)
    allele = "HLA-B*08:01"
    path = tmp_path / "screen.yaml"
    flyby.screen(
        expression_tpm=expr,
        rna_mode="markers",
        rna_min_genes=100,
        cancer_type_hint="SKCM",
        hla_rna_counts={allele: 50},
        output_yaml=path,
    )
    saved = flyby.load_screen_yaml(path)
    assert not saved.rna_context.background_fractions
    profile = flyby.run(screen_result=saved, rna_min_genes=100)
    ctx = profile.rna_context
    assert ctx.analysis_mode == "auto" and ctx.cancer_type_hint == "SKCM"
    assert ctx.hla_rna_counts == {allele: 50}
    assert ctx.background_fractions == pytest.approx({"immune": 0.3, "stromal": 0.45})
    assert not flyby.run(screen_result=saved, rna_min_genes=101).rna_context.background_fractions
    assert flyby.run(rna_context=saved.rna_context).rna_context.analysis_mode == "markers"


def test_packaged_models_run_without_cached_data(monkeypatch):
    def uncached(*args):
        pytest.fail("opened source references")

    monkeypatch.setattr(references, "_local_path", uncached)
    data = references._bundle()
    assert data["weights"].shape == (len(data["genes"]), len(data["labels"]))
    assert len(data["signatures"]) == len(data["content"])
    # The deployed linear projection must interpolate endpoints, with separate
    # units and no feedback into the DNA model even at a clipped boundary.
    tpm = dict.fromkeys(data["bg_genes"].tolist(), 0.0)
    tpm.update({str(g): float(i % 12) for i, g in enumerate(data["genes"])})
    tpm.update({str(g): float(i % 7) for i, g in enumerate(data["signatures"])})
    tpm["UNMODELED"] = 1e6 - sum(tpm.values())
    assert len(references.cell_line_matches(tpm)) == 3
    assert not references.cell_line_matches(dict.fromkeys(tpm, 42.0))
    ctx = flyby.contextualize_rna(tpm, cancer_type_hint="BRCA")
    assert ctx.rna_purity_estimate is not None
    assert ctx.rna_purity_confidence == "low"
    p = flyby.run(rna_context=ctx)
    assert p.purity.estimate is None
    evidence = flyby.purity_evidence(p)["estimates"]
    assert len(evidence) == 1 and evidence[0]["quantity"] == "rna_tumor_content_estimate"
    assert evidence[0]["uncertainty"]["is_calibrated_ci"] is False
    assert evidence[0]["qc"]["status"] == "warn" and "low_confidence" in evidence[0]["qc"]["flags"]
    assert not references.rna_content({"TP53": 1e6})
    assert not references.rna_content(dict.fromkeys(tpm, 0.0))
    assert flyby.contextualize_rna(tpm, cancer_type_hint="B_ALL").rna_purity_estimate is None
