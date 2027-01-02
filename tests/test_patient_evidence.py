import json
from pathlib import Path

import numpy as np
import pytest
import yaml

from flyby.cli import main
from flyby.fingerprint import compare_fingerprints, load_panel
from flyby.mixture import estimate_mixture, screen_pair
from flyby.models import Variant
from flyby.patient import _manifest, profile_patient
from flyby.trajectories import _markers, _observation

EXAMPLE = Path("examples/patient.yaml")


def synthetic_counts(af, *, fraction=0, error=0.005):
    rng = np.random.default_rng(918)
    n = len(af)
    donor, other = rng.binomial(2, af, (2, n)) / 2
    target = (1 - fraction) * donor + fraction * other
    normal = np.column_stack((np.full(n, 80), np.rint(80 * donor).astype(int)))
    mixed = np.column_stack((np.full(n, 80), rng.binomial(80, error + (1 - 2 * error) * target)))
    return normal, mixed


def test_directional_mixture_detects_low_fraction_and_profiles_background():
    sites = [Variant(f"chr{i % 5 + 1}", i + 1, "A", "C") for i in range(800)]
    af = np.linspace(0.2, 0.8, len(sites))
    normal, mixed = synthetic_counts(af, fraction=0.05)
    result = estimate_mixture(sites, af, normal, mixed)
    assert result["status"] == "possible_mixture" and result["log10_gain"] > 3
    assert result["fraction"] == pytest.approx(0.05, abs=0.015)
    assert result["support_range"][0] <= result["fraction"] <= result["support_range"][1]
    assert estimate_mixture(sites, af, mixed, normal)["fraction"] is None
    flipped = [np.column_stack((d, d - a)) for d, a in (normal.T, mixed.T)]
    assert estimate_mixture(sites, 1 - af, *flipped) == result
    for error in (0.005, 0.025, 0.04):
        x, y = synthetic_counts(af, error=error)
        clean = estimate_mixture(sites, af, x, y)
        assert clean["status"] == "no_clear_signal" and clean["fraction"] is None
    assert estimate_mixture(sites, af, normal, mixed * 0)["status"] == "insufficient"
    assert estimate_mixture([sites[0]] * len(af), af, normal, mixed)["status"] == "insufficient"


def test_mixture_withheld_for_ineligible_comparisons():
    runs = dict(a=dict(specimen="n", assay="WGS"), b=dict(specimen="t", assay="WES"))
    roles = dict(n="normal", t="tumor")
    base = dict(left="a", right="b", status="match", flags=[], shared_material=None)
    for overrides in [
        dict(status="conflict"),
        dict(status="insufficient"),
        dict(shared_material="extraction"),
        dict(status="review", flags=["relative_model_favored"]),
    ]:
        assert not screen_pair(dict(base, **overrides), runs, roles, {}, [], [])
    assert not screen_pair(base, runs, dict(n="tumor", t="tumor"), {}, [], [])
    runs["b"]["assay"] = "RNA"
    assert not screen_pair(base, runs, roles, {}, [], [])


def patient_inputs(root):
    case = yaml.safe_load(EXAMPLE.read_text())
    case.pop("normal_candidates")
    case["runs"] = [case["runs"][i] for i in (0, 1, 2, 7)]
    case["runs"][1].update(somatic_vcf="first.vcf", somatic_available_day=5)
    case["runs"][3].update(somatic_vcf="later.vcf")
    path = root / "case.yaml"
    path.write_text(yaml.safe_dump(case))
    (root / "example").mkdir()
    for run in case["runs"]:
        (root / run["path"]).touch()
    panel = root / "panel.vcf"
    with panel.open("w") as f:
        f.write("#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n")
        for i in range(800):
            f.write(f"{i % 5 + 1}\t{1 + i // 5 * 250000}\t.\tA\tC\t.\tPASS\tAF=0.5\n")
    return path, panel


def write_vcf(path, markers):
    with path.open("w") as f:
        f.write("#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n")
        for i in markers:
            f.write(f"chr2\t{i}\t.\tA\tC\t.\tPASS\t.\n")
        f.write("chr2\t12\t.\tA\tG\t.\tLowQual\t.\n")
        f.write("chr2\t13\t.\tA\tAG\t.\tPASS\t.\n")


@pytest.mark.parametrize("mode", [True, "shared"])
def test_mixture_triggers_review_before_hla_and_somatic_io(tmp_path, monkeypatch, mode):
    path, panel = patient_inputs(tmp_path)
    sites, af = load_panel(panel, "GRCh38", 1000)
    normal, mixed = synthetic_counts(af, fraction=0.04)
    baseline = compare_fingerprints(sites, af, normal, mixed, left_imbalance=False, right_imbalance=True)
    assert baseline["status"] == "match"

    def counts(bam, *args):
        return mixed if bam.stem == "R02" else normal

    monkeypatch.setattr("flyby.patient.fingerprint", counts)
    report = profile_patient(path, panel, track_somatic=True, joint_hla=mode)
    assert report["review_required"]
    assert report["joint_hla"]["status"] == report["somatic"]["status"] == "blocked_identity"
    first = report["pairs"][0]
    assert first["status"] == "review" and "dna_mixture_signal" in first["flags"]
    assert [(x["anchor"], x["target"]) for x in first["mixtures"]] == [("R01", "R02")]


def test_track_measurements_preserves_depth_visit_and_assay(tmp_path, monkeypatch, capsys):
    path, panel = patient_inputs(tmp_path)
    normal, _ = synthetic_counts(np.full(800, 0.5))
    monkeypatch.setattr("flyby.patient.fingerprint", lambda *args: normal)
    calls = []

    def pileup(bam, sites, reference_filename, biallelic_only, pseudobulk):
        assert biallelic_only
        calls.append(bam.stem)
        data = {
            "R01": [(60, 0)] * 4 + [(80, 10), (80, 2)],
            "R02": [(60, 12)] * 3 + [(60, 0)] + [(60, 12)] * 2,
            "R03": [(60, 0), (4, 1)],
            "R08": [(60, 10), (58, 0), (59, 0), (60, 9), (60, 0), (60, 0)],
        }
        return {"bulk": {s.mutation_id: t for s, t in zip(sites, data[bam.stem], strict=False)}}

    monkeypatch.setattr("flyby.trajectories.pileup_counts", pileup)
    early = profile_patient(path, panel, as_of_day=4, track_somatic=True)
    assert early["somatic"]["status"] == "no_markers" and not calls
    write_vcf(tmp_path / "first.vcf", [1, 1, 2, 3, 5, 6])
    before = profile_patient(path, panel, as_of_day=5, track_somatic=True)
    assert len(before["somatic"]["markers"]) == 5
    assert "R08" not in json.dumps(before) and not before["somatic"]["tumor_dna_pairs"]
    calls.clear()
    write_vcf(tmp_path / "later.vcf", [1, 4])
    assert main(["patient", "--manifest", str(path), "--sites-vcf", str(panel), "--track-somatic"]) == 0
    raw = capsys.readouterr().out
    assert "first.vcf" not in raw and "later.vcf" not in raw
    result = json.loads(raw)["somatic"]
    assert calls == ["R01", "R02", "R03", "R08"]
    assert result["markers"][0]["sources"] == ["R02", "R08"]
    assert result["markers"][2]["runs"]["R03"]["state"] == "uncovered"
    assert result["markers"][4]["normal"] == "strong_normal_support"
    assert result["markers"][5]["normal"] == "normal_trace"
    assert result["tumor_dna_pairs"] == [
        dict(
            left="R02",
            right="R08",
            shared=1,
            left_only=1,
            right_only=1,
            inconclusive_other=1,
            neither_supported=0,
            excluded_normal=2,
        )
    ]
    assert len(result["normal_checks"]) == 2
    assert result["normal_checks"][0]["strong_normal_support"] == 1
    assert "somatic" not in profile_patient(path, panel)

    case = yaml.safe_load(path.read_text())
    case["runs"][3]["purity"] = 0.02
    path.write_text(yaml.safe_dump(case))
    low = profile_patient(path, panel, track_somatic=True)
    assert low["runs"][3]["purity"] == 0.02
    assert low["somatic"]["markers"] == result["markers"]
    (pair,) = low["somatic"]["tumor_dna_pairs"]
    assert pair["purity_limited_markers"] == [result["markers"][2]["marker"]]
    assert (pair["left_only"], pair["right_only"], pair["inconclusive_other"]) == (0, 1, 2)
    assert "purity" not in json.dumps(profile_patient(path, panel, as_of_day=5))


def test_marker_validation_and_zero_power(tmp_path):
    assert _observation(0, 0)["fraction"] is None
    assert _observation(14, 4)["state"] == "trace"
    assert _observation(58, 0)["state"] == "low_power"
    assert _observation(59, 0)["state"] == "zero_below_5pct"
    path, _ = patient_inputs(tmp_path)
    case = yaml.safe_load(path.read_text())
    for i, fields in [
        (0, dict(somatic_vcf="n.vcf")),
        (2, dict(somatic_vcf="rna.vcf")),
        (3, dict(somatic_available_day=2)),
    ]:
        data = yaml.safe_load(yaml.safe_dump(case))
        data["runs"][i].update(fields)
        path.write_text(yaml.safe_dump(data))
        with pytest.raises(ValueError, match=r"Somatic|somatic"):
            _manifest(path, None)
    write_vcf(tmp_path / "first.vcf", [1])
    later = tmp_path / "later.vcf"
    write_vcf(later, [1])
    later.write_text(later.read_text().replace("\tA\tC", "\tT\tC"))
    runs = {r["id"]: r for r in case["runs"]}
    with pytest.raises(ValueError, match="reference bases"):
        _markers(runs, tmp_path)
    later.write_text("##contig=<ID=1,length=249250621>\n" + later.read_text())
    with pytest.raises(ValueError, match="build"):
        _markers(runs, tmp_path)


def test_blocked_mixture_grid_matches_direct_genotype_sum_across_blocks():
    from math import lgamma

    from flyby.mixture import _ERRORS, _FRACTIONS, _profile

    rng = np.random.default_rng(34)
    depth = rng.integers(20, 250, 519)
    af = rng.uniform(0.2, 0.8, len(depth))
    n = np.minimum(depth, 100)
    k = rng.binomial(depth, 0.03) * (n / depth)
    values = _profile(n, k, af)
    choose = np.array([lgamma(d + 1) - lgamma(a + 1) - lgamma(d - a + 1) for d, a in zip(n, k, strict=True)])
    for i, fraction in enumerate(_FRACTIONS):
        for j, error in enumerate(_ERRORS):
            prob = 0
            for copies, prior in enumerate(((1 - af) ** 2, 2 * af * (1 - af), af**2)):
                f = error + fraction * (1 - 2 * error) * copies / 2
                prob += prior * np.exp(choose) * f**k * (1 - f) ** (n - k)
            assert values[i, j] == pytest.approx(np.log(0.99 * prob + 0.01 / (n + 1)).sum(), rel=1e-11)
