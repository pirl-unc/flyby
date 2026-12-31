"""Check that synonymous nucleotide variants participate in typing and counting."""

import random

import pytest

from flyby import infer_hla_candidates, load_hla_panel
from flyby.hla import count_allele_reads_from_sequences, fetch_imgt_hla_fasta
from flyby.hla_typing import hla_from_alignments


def _panel():
    # Synthetic analogue of the B*08:01:04 synonymous change and B*08:284Q insertion.
    rng = random.Random(829)
    a, b = ("".join(rng.choices("ACGT", k=780)) for _ in range(2))
    a = a[:303] + "CTG" + a[306:]
    return {
        "HLA-B*08:01:01:01": a,
        "HLA-B*08:01:04": a[:303] + "T" + a[304:],
        "HLA-B*08:284Q": a[:471] + a[459:471] + a[471:],
        "HLA-B*40:02:01:01": b,
    }


def _fasta(tmp_path, panel):
    path = tmp_path / "panel.fa"
    path.write_text("".join(f">HLA:HLA{i} {a[4:]} {len(s)} bp\n{s}\n" for i, (a, s) in enumerate(panel.items())))
    return path


@pytest.mark.parametrize("reverse", [False, True])
def test_distinct_coding_templates_compete_before_normalization(tmp_path, reverse):
    panel = _panel()
    a, expressed, _, b = panel.values()
    panel["HLA-B*08:01:01:02"] = a  # identical CDS in a second genomic record
    path = _fasta(tmp_path, dict(reversed(panel.items())) if reverse else panel)
    refs = load_hla_panel(path)
    assert set(refs.values()) == set(panel.values()) and len(refs) == 4
    assert set(load_hla_panel(path, ["B*08:01"]).values()) == {a, expressed}
    assert load_hla_panel(path, ["B*08:01:04"]) == {"HLA-B*08:01:04": expressed}
    assert list(load_hla_panel(path, ["B*08:01:01:02"]).values()) == [a]
    assert infer_hla_candidates([expressed, b] * 5, refs) == {"HLA-B*08:01": expressed, "HLA-B*40:02": b}
    assert infer_hla_candidates([a, b] * 5, refs) == {"HLA-B*08:01": a, "HLA-B*40:02": b}


def test_ambiguity_resolves_at_reporting_resolution():
    a, expressed, _, b = _panel().values()
    variants = {"HLA-B*08:01:01": a, "HLA-B*08:01:04": expressed}
    # Neither the synonymous site nor any spanning sequence is visible.
    assert set(infer_hla_candidates([a[:220]] * 4, variants)) == {"HLA-B*08:01"}
    assert not infer_hla_candidates([a[:220]] * 4, {**variants, "HLA-B*15:01": a})
    # Two distinct sequences in a single family cannot displace a supported partner.
    refs = {**variants, "HLA-B*40:02": b}
    assert set(infer_hla_candidates([a, expressed, b] * 4, refs)) == {"HLA-B*08:01", "HLA-B*40:02"}
    assert set(infer_hla_candidates([a, expressed] * 4, variants)) == {"HLA-B*08:01"}


def test_conflicting_identical_labels_require_distinct_names(tmp_path):
    path = tmp_path / "bad.fa"
    path.write_text(">B*08:01:04\nACGT\n>HLA-B*08:01:04\nAAGT\n")
    with pytest.raises(ValueError, match="Conflicting FASTA"):
        load_hla_panel(path)


@pytest.mark.parametrize("backend", ["numpy", "auto"])
def test_typed_templates_vote_together_without_junction_words(backend):
    a, expressed, _, b = _panel().values()
    refs = {"B*08:01:04": expressed, "B*08:01:01": a, "B*40:02": b}
    reads = [a[293:314], expressed[293:314], b[:21], expressed[-10:] + a[:11]]
    counts, _ = count_allele_reads_from_sequences(reads, refs, backend=backend)
    assert counts == {"HLA-B*08:01": 2, "HLA-B*40:02": 1}


def test_selected_sequence_reaches_counts_and_cells(monkeypatch):
    a, expressed, _, b = _panel().values()
    reads = [expressed, b] * 5
    monkeypatch.setattr("flyby.hla_typing.iter_bam_region_sequences", lambda *args, **kw: iter(reads))
    monkeypatch.setattr("flyby.hla.iter_bam_region_sequences", lambda *args, **kw: iter([expressed[293:314], b[:21]]))
    kwargs = dict(fasta=None, genome_build="GRCh38", backend="numpy")
    refs = dict(reversed(_panel().items()))
    counts, selected, _, _ = hla_from_alignments({"rna": "rna", "cells": "cells"}, [], refs, **kwargs)
    assert selected == {"HLA-B*08:01": expressed, "HLA-B*40:02": b}
    assert counts["rna"] == {"HLA-B*08:01": 1, "HLA-B*40:02": 1}
    # The explicit third field must constrain selection even if another record comes last.
    for allele, expected in (("B*08:01:01", a), ("B*08:01:04", expressed)):
        counts, selected, _, _ = hla_from_alignments({"rna": "rna"}, [allele, "B*40:02"], refs, **kwargs)
        assert selected["HLA-B*08:01"] == expected
        assert counts["rna"]["HLA-B*08:01"] == int(expected == expressed)


def test_reference_format_by_assay(monkeypatch, tmp_path):
    fetched = []

    def fetch(url, *, filename, subdir, decompress):
        fetched.append((url.split("/")[-1], filename, subdir, decompress))
        return tmp_path / filename

    monkeypatch.setattr("flyby.hla.datacache.fetch_file", fetch)
    fetch_imgt_hla_fasta(genomic=True)
    fetch_imgt_hla_fasta(genomic=False)
    assert fetched == [
        ("hla_gen.fasta.zip", "imgt_hla_3650_hla_gen.fasta", "flyby", True),
        ("hla_nuc.fasta", "imgt_hla_3650_hla_nuc.fasta", "flyby", False),
    ]
