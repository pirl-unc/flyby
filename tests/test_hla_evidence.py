"""Agreement between HLA profiling, reusable screens, reports and Vaxrank."""

import csv
import json

import pytest
import yaml

import flyby
from flyby.cli import main

A = "HLA-A*01:01"
B1, B2, B3 = "HLA-B*08:01", "HLA-B*40:02", "HLA-B*07:02"


@pytest.mark.parametrize("field", ["hla_rna_counts", "hla_dna_counts", "normal_hla_dna_counts", None])
def test_screen_retains_unmeasured_typed_alleles(tmp_path, field):
    args = {"typed_alleles": ["B*08:01", B2]}
    if field:
        args[field] = {B1: 50}
    direct = flyby.run(**args)
    path = tmp_path / "s.yaml.gz"
    screen = flyby.screen(**args, output_yaml=path)
    for saved in (screen, flyby.load_screen_yaml(path)):
        integrated = flyby.run(screen_result=saved)
        assert integrated.hla_immune.alleles == direct.hla_immune.alleles
        assert all(a.status == "unassessed" for a in integrated.hla_immune.alleles)
        assert saved.typed_alleles == (B1, B2)


def test_cli_screen_measured_zero_and_legacy_screen(tmp_path):
    counts = tmp_path / "counts.json"
    counts.write_text(json.dumps({B1: 30, B2: 0}))
    saved = tmp_path / "screen.yml"
    assert (
        main(
            [
                "screen",
                "--typed-alleles",
                f"{A},{B1},{B2}",
                "--hla-rna-counts",
                str(counts),
                "-o",
                str(saved),
                "--quiet",
            ]
        )
        == 0
    )
    out = tmp_path / "out"
    assert main(["integrate", "--screen-yaml", str(saved), "-o", str(out), "--quiet"]) == 0
    calls = json.loads((out / "mhc_allele_status.json").read_text())["alleles"]
    assert [(a["allele"], a["bulk_rna_allele_ratio"]) for a in calls] == [(A, None), (B1, 1.0), (B2, 0.0)]
    data = yaml.safe_load(saved.read_text())
    data.pop("typed_alleles")
    saved.write_text(yaml.safe_dump(data))
    legacy = flyby.run(screen_result=flyby.load_screen_yaml(saved))
    assert flyby.hla_expression(legacy)["HLA-B"]["shares"] == {B1: 1.0, B2: 0.0}


def test_screen_accepts_new_locus_and_explicit_retyping():
    saved = flyby.screen(typed_alleles=[B1, B2])
    result = flyby.run(screen_result=saved, hla_rna_counts={A: 50, B1: 40})
    assert {a.allele for a in result.hla_immune.alleles} == {A, B1, B2}
    revised = flyby.run(screen_result=saved, typed_alleles=[B1, B3], hla_rna_counts={B1: 30, B3: 70})
    assert flyby.hla_expression(revised)["HLA-B"]["shares"] == {B1: 0.3, B3: 0.7}


@pytest.mark.parametrize("assay", ["rna", "dna", "both"])
def test_ambiguous_locus_cannot_produce_pairwise_calls(assay):
    counts = {B1: 500, B2: 450, B3: 1, A: 45}
    p = flyby.run(hla_rna_counts=counts if assay != "dna" else None, hla_dna_counts=counts if assay != "rna" else None)
    calls = p.hla_immune.alleles
    assert calls[0].allele == A and calls[0].status == "intact"
    for call in calls[1:]:
        assert call.status == "unassessed"
        assert call.rna_fraction is call.dna_fraction is call.allele_copy_number is None
        assert (call.dna_reads if assay == "dna" else call.rna_reads) == counts[call.allele]
        assert "ambiguous" in call.evidence_note
    assert not flyby.hla_expression(p)["HLA-B"]["shares"]
    for row in p.hla_immune.to_vaxrank_mhc_allele_status()["alleles"][1:]:
        assert row["status"] == "unknown" and row["bulk_rna_allele_ratio"] is None


@pytest.mark.parametrize("reads,minimum,expected", [(1, 20, None), (24, 25, None), (25, 25, 1.0), (5, 5, 1.0)])
def test_rna_threshold_applies_to_every_export(tmp_path, reads, minimum, expected):
    p = flyby.run(
        hla_rna_counts={B1: reads, B2: 0},
        hla_dna_counts={B1: 40, B2: 40},
        min_allele_reads=minimum,
        output_dir=tmp_path,
    )
    pair = [None, None] if expected is None else [1.0, 0.0]
    assert [a.rna_fraction for a in p.hla_immune.alleles] == pair
    assert [a.rna_reads for a in p.hla_immune.alleles] == [reads, 0]
    assert [a.status for a in p.hla_immune.alleles] == ["intact", "intact" if expected is None else "silenced_rna"]
    result = json.loads((tmp_path / "mhc_allele_status.json").read_text())
    assert [a["bulk_rna_allele_ratio"] for a in result["alleles"]] == pair
    with (tmp_path / "hla.tsv").open() as f:
        assert [a["rna_fraction"] for a in csv.DictReader(f, delimiter="\t")] == [
            "" if v is None else str(v) for v in pair
        ]
    assert bool(flyby.hla_expression(p)["HLA-B"]["shares"]) == (expected is not None)


def test_typed_third_allele_blocks_library_splits(tmp_path):
    saved = flyby.screen(typed_alleles=[B1, B2, B3])
    p = flyby.run(screen_result=saved, hla_rna_counts={"short": {B1: 50, B2: 0}}, output_dir=tmp_path)
    assert all(a.status == "unassessed" for a in p.hla_immune.alleles)
    with (tmp_path / "hla_rna_libraries.tsv").open() as f:
        rows = list(csv.DictReader(f, delimiter="\t"))
    assert {row["allele"]: row["reads"] for row in rows} == {B1: "50", B2: "0"}
    assert all(not row["share"] for row in rows)


def test_normalized_alleles_and_independent_depth_gates():
    result = flyby.profile_hla(
        [B1, "B*08:01:01", B2], dna_counts={B1: 1, B2: 0}, normal_dna_counts={B1: 0, B2: 1}, rna_counts={B1: 12, B2: 8}
    )
    assert [a.rna_fraction for a in result.alleles] == [0.6, 0.4]
    assert all(a.dna_fraction is None and a.normal_fraction is None for a in result.alleles)
    assert all(a.status == "intact" for a in result.alleles)


def test_provisional_alleles_never_become_typed():
    from flyby.pipeline import as_screen

    calls = flyby.profile_hla([B1, B2], rna_counts={B1: 40, B2: 0}, inferred=True)
    assert all(a.rna_fraction is None for a in calls.alleles)
    assert as_screen(flyby.TumorProfile("p", "GRCh38", None, calls, None)).typed_alleles == ()
