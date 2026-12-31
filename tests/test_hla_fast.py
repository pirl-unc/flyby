"""Differential tests for typed voting, reference reuse and device aliases."""

import random
from types import SimpleNamespace

import pytest

from flyby import cn
from flyby.hla import count_allele_reads_from_sequences, encode_kmers_2bit
from flyby.hla_typing import _reference_words, infer_hla_candidates


def test_mps_alias_reports_canonical_backend(monkeypatch):
    available = {"openmp": "ok", "metal": "ok"}
    fake = SimpleNamespace(available_backends=lambda: available)
    monkeypatch.setattr(cn.importlib, "import_module", lambda _: fake)
    assert cn.resolve_array_backend("parakeet:mps") == "parakeet:metal"
    assert cn.resolve_array_backend("auto") == "parakeet:openmp"
    del available["metal"]
    with pytest.raises(RuntimeError, match="Metal device"):
        cn.resolve_array_backend("parakeet:mps")


@pytest.mark.parametrize("threshold", [1, 4])
def test_voting_preserves_read_offsets_and_resets(threshold):
    rng = random.Random(71)
    a, b = ("".join(rng.choices("ACGT", k=1000)) for _ in range(2))
    panel = {"B": b, "A": a}
    reads = [""] * 1024 + [
        a[:21],
        a.lower(),
        b,
        b.translate(str.maketrans("ACTG", "TGAC"))[::-1],
        a[:30] + "N" + b[:30],
        a[:10],
        a[10:21],
        "N" * 45,
    ] * 157
    assert not encode_kmers_2bit("A" * 10 + "é" + "A" * 11)

    def run(backend):
        assignments = []
        counts, used = count_allele_reads_from_sequences(
            iter(reads),
            panel,
            backend=backend,
            min_hits_per_read=threshold,
            on_assignment=lambda i, allele: assignments.append((i, allele)),
        )
        return counts, assignments, used

    expected, callbacks, _ = run("numpy")
    actual, observed, used = run("auto")
    assert actual == expected and observed == callbacks
    if cn.resolve_array_backend() != "numpy":
        assert used.startswith("parakeet:")
    assert count_allele_reads_from_sequences([], panel)[0] == {"A": 0, "B": 0}
    assert count_allele_reads_from_sequences([a], dict.fromkeys(panel, a))[0] == {"A": 0, "B": 0}
    assert count_allele_reads_from_sequences(["A" * 21], {"A": "A" * 21, "B": "C" * 21})[0]["A"] == 1


def test_reference_cache_is_content_keyed_and_does_not_share_counts():
    panel = {"HLA-A*01:01": "ACGTACGTACACCCGGTTAGTGTTAGTGTT"}
    reads = list(panel.values()) * 4
    assert infer_hla_candidates(reads, panel) == panel
    hits = _reference_words.cache_info().hits
    assert not infer_hla_candidates([], panel)
    assert _reference_words.cache_info().hits == hits + 1
    panel["HLA-A*01:01"] = "C" * 50
    assert not infer_hla_candidates(reads, panel)


def test_fasta_cache_isolated_by_file_version_and_selection(tmp_path):
    from flyby.hla_typing import _read_panel, load_hla_panel

    path = tmp_path / "hla.fa"
    path.write_text(">HLA:001 HLA-B*08:01\nACGT\n>HLA:002 B*40:02\nCGTT\n")
    before = load_hla_panel(path)
    assert set(before) == {"HLA-B*08:01", "HLA-B*40:02"}
    hits = _read_panel.cache_info().hits
    before.clear()
    assert len(load_hla_panel(path)) == 2
    assert _read_panel.cache_info().hits == hits + 1
    assert load_hla_panel(path, ["B*08:01"]) == {"HLA-B*08:01": "ACGT"}
    path.write_text(">HLA:003 B*08:01\nTGTCA\n")
    assert load_hla_panel(path) == {"HLA-B*08:01": "TGTCA"}
