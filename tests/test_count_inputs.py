"""Count fields must survive storage and filtering without reinterpretation."""

import json

import numpy as np
import pytest

import flyby as f
from flyby.models import ClonalityRow

PAIR = ("A*01:01", "A*02:01")


@pytest.mark.parametrize("assay", ["dna_counts", "normal_dna_counts", "rna_counts"])
@pytest.mark.parametrize("bad", [0.9, -1, np.nan, np.inf, True, np.bool_(True), "2"])
def test_malformed_support_cannot_trigger_hla_calls(assay, bad):
    with pytest.raises(ValueError, match="nonnegative integer"):
        f.profile_hla(PAIR, **{assay: {PAIR[0]: 20, PAIR[1]: bad}})


@pytest.mark.parametrize("invalid", [1.2, np.nan, np.inf, False])
def test_counts_rejected_before_model_or_cell_thresholds(invalid):
    for kwargs in (
        dict(depth=invalid),
        dict(depth=10, alt_count=invalid),
        dict(normal_depth=10, normal_alt=invalid),
        dict(rna_depth=10, rna_alt=invalid),
    ):
        with pytest.raises(ValueError, match="integer"):
            f.Variant("1", 1, "T", "A", **kwargs)
    with pytest.raises(ValueError, match="integer"):
        ClonalityRow("m", "a", 10, invalid, 2, 1, 1, 0.75)
    with pytest.raises(ValueError, match="integer"):
        f.SvEvent("s", "1", 20, "1", 40, "DEL", normal_support=invalid)
    data = f.CellData(np.ones((2, 2)), ["a", "b"], ["B2M", "X"], ["t", "n"])
    with pytest.raises(ValueError, match="integer"):
        f.profile_cells(data, variants={"a": {"m": (10, invalid)}}, min_alt=3)
    with pytest.raises(ValueError, match="integer"):
        f.profile_cells(data, hla={"a": {PAIR[0]: invalid}})


def test_negative_support_and_nonfinite_sv_fraction():
    for kwargs in (dict(support_reads=-3), dict(vaf=np.nan), dict(normal_vaf=1.1)):
        with pytest.raises(ValueError):
            f.SvEvent("s", "1", 20, "1", 40, "DEL", **kwargs)


def test_numpy_read_counts_are_serializable(tmp_path):
    v = f.Variant("1", 1, "A", "G", np.uint16(20), np.int32(7))
    assert json.loads(json.dumps(v.to_dict()))["vaf"] == 0.35
    counts = {PAIR[0]: np.int64(35), PAIR[1]: np.uint32(5)}
    for rna in (counts, {"library": counts}):
        path = tmp_path / "screen.yaml"
        f.screen(typed_alleles=PAIR, hla_dna_counts=counts, hla_rna_counts=rna, output_yaml=path)
        result = f.run(screen_result=f.load_screen_yaml(path))
        assert [(a.dna_reads, a.rna_reads) for a in result.hla_immune.alleles] == [(35, 35), (5, 5)]
