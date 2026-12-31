"""Mixed records and sample-role simulations for structural variants."""

import pytest

from flyby import parse_sv_vcf, run


def _write(path, names, rows):
    header = "#CHROM POS ID REF ALT QUAL FILTER INFO FORMAT " + names
    path.write_text("\n".join("\t".join(row.split()) for row in [header, *rows]) + "\n")
    return path


def test_non_events_cannot_disrupt_immune_locus(tmp_path):
    alts = ["A", "G", ".", "*", "N", "<NON_REF>", "<*>", "C,G", "C,<NON_REF>"]
    path = _write(tmp_path / "mixed.vcf", "T", [f"6 31354000 . A {x} . PASS . AD 80,20" for x in alts])
    assert parse_sv_vcf(path) == ()
    p = run(sv_vcf=path, typed_alleles=["B*08:01", "B*40:02"])
    assert not p.annotated_svs
    assert not any(a.status == "sv_disrupted_dna" for a in p.hla_immune.alleles)


def test_unmated_and_distinct_unnamed_junctions(tmp_path):
    path = _write(
        tmp_path / "b.vcf",
        "T",
        [
            "1 100 . A <DEL> . PASS END=300 AD 80,20",
            "1 100 . A <DEL> . PASS END=400 AD 80,20",
            "1 101 . A A. . PASS . AD 80,20",
            "1 102 . ATGT A . PASS . AD 80,20",
        ],
    )
    first, second, single, deletion = parse_sv_vcf(path)
    assert first.sv_id != second.sv_id
    assert single.is_unmated and single.svtype == "SGL"
    assert deletion.pos2 == 105 and deletion.svtype == "DEL"
    _write(path, "T", ["1 100 . A <DEL>,<DUP> . PASS END=300 AD 80,10,10"])
    with pytest.raises(ValueError, match="multiallelic SV"):
        parse_sv_vcf(path)


@pytest.mark.parametrize("swap", [False, True])
def test_explicit_controls_and_selected_sample_fraction(tmp_path, swap):
    controls = [("blood", "75,25"), ("normal", "100,0")][:: -1 if swap else 1]
    names = "tumor " + " ".join(name for name, _ in controls)
    fields = " ".join(count for _, count in controls)
    row = f"1 100 s A <DEL> . PASS VAF=0.9;END=500 AD 80,20 {fields}"
    path = _write(tmp_path / "mixed.vcf", names, [row])
    with pytest.raises(ValueError, match="Ambiguous SV"):
        parse_sv_vcf(path)
    (event,) = parse_sv_vcf(path, normal_sample="blood")
    assert (event.support_reads, event.vaf, event.normal_vaf) == (20, 0.2, 0.25)
    _write(path, "tumor blood blood", [row])
    with pytest.raises(ValueError, match="Duplicate"):
        parse_sv_vcf(path, tumor_sample="tumor", normal_sample="blood")


def test_site_support_cannot_promote_an_uncovered_tumor(tmp_path):
    path = _write(
        tmp_path / "support.vcf",
        "tumor normal",
        [
            "1 100 s A <DEL> . PASS SUPPORT=8;END=900 GT:AD ./.:0,0 0/1:12,8",
            "1 101 t A <DEL> . PASS SUPPORT=8;END=900 GT 0/0 0/1",
        ],
    )
    assert not parse_sv_vcf(path)
