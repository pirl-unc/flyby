from pathlib import Path

import pytest

from flyby import Variant, mutation_table, run

EXAMPLES = Path(__file__).parents[1] / "examples"


def test_readme_example_and_background_sensitivity(tmp_path):
    p = run(
        somatic_vcf=EXAMPLES / "somatic.vcf",
        expression_tpm=EXAMPLES / "expression.tsv",
        background_tpm={"B2M": 100},
        output_dir=tmp_path,
        backend="numpy",
    )
    gene = next(g for g in p.hla_immune.immune_genes if g.gene == "B2M")
    assert gene.potential_loss_of_function and gene.expression == "high_in_panel"
    assert gene.tumor_tpm_rna_model is None
    assert gene.tumor_tpm_equal_yield == pytest.approx(400, abs=12)
    assert gene.tpm_at_lower_purity > gene.tumor_tpm_equal_yield > gene.tpm_at_upper_purity
    assert len(p.clonality.variants) == 16
    assert "B2M" in (tmp_path / "summary.md").read_text()


def test_only_explicit_vafs_never_acquire_synthetic_counts():
    p = run(variants=[Variant("chr1", i + 1, "C", "T", vaf=0.25) for i in range(12)])
    assert p.purity.estimate == 0.5 and p.purity.method == "diploid_vaf_unweighted"
    assert p.clonality is None
    assert all(row["ccf_single_copy"] == 1.0 and row["depth"] is None for row in mutation_table(p))
