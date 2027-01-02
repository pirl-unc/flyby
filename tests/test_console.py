"""Terminal help, live progress, structured output and human summaries."""

import gzip
import json
import sys

import pytest

from flyby.cli import main
from flyby.console import summary
from flyby.patient import _marker_updates


def test_help_is_layered_and_keeps_advanced_options(capsys):
    assert main([]) == 0
    top = capsys.readouterr().out
    assert "Workflows" in top and "Focused analyses" in top and "flyby patient" in top
    for flag in ("--help", "--help-all"):
        with pytest.raises(SystemExit) as exc:
            main(["run", flag])
        assert exc.value.code == 0
        output = capsys.readouterr().out
        assert output.splitlines()[1] == ""
        assert "DNA and somatic variants" in output and "Terminal output" in output
        assert "--summary" in output and "--help-all" in output
        assert ("--segmentation-penalty" in output) == (flag == "--help-all")
        assert ("--cell-layer" in output) == (flag == "--help-all")


@pytest.mark.parametrize(
    "tty,flags,visible",
    [(False, [], False), (True, [], True), (True, ["--no-progress"], False), (False, ["--progress"], True)],
)
def test_progress_keeps_json_clean_and_omits_identifiers(monkeypatch, capsys, tmp_path, tty, flags, visible):
    monkeypatch.setattr(sys.stderr, "isatty", lambda: tty)
    out = tmp_path / "secret_directory"
    assert (
        main(["run", "--patient-id", "secret_case", "--somatic-vcf", "examples/somatic.vcf", "-o", str(out), *flags])
        == 0
    )
    streams = capsys.readouterr()
    assert json.loads(streams.out)["n_mutations"] == 16
    assert (out / "summary.md").is_file()
    if visible:
        assert streams.err.startswith("[00:") and "Integrating variant evidence" in streams.err
        assert streams.err.endswith("Done. Results saved.\n") and "secret" not in streams.err
    else:
        assert not streams.err


def test_patient_summary_and_full_report(monkeypatch, capsys, tmp_path):
    def patient(*, progress, **kwargs):
        progress("Checking identity")
        return dict(
            specimens=[{}, {}],
            runs=[{}, {}, {}],
            review_required=False,
            status_counts={"match": 3},
            joint_hla=dict(
                status="provisional",
                model="shared",
                excluded_replicates=["x"],
                review_loci=["HLA-B"],
                loci={
                    "HLA-B": dict(
                        status="supported", calls=["HLA-B*08:01", "HLA-B*40:02"], review_reasons=["library_sensitive"]
                    )
                },
            ),
        )

    monkeypatch.setattr("flyby.patient.profile_patient", patient)
    path = tmp_path / "full.json.gz"
    args = ["patient", "--manifest", "case.yaml", "--sites-vcf", "panel.vcf", "--joint-hla", "shared", "-o", str(path)]
    assert main([*args, "--progress", "--summary"]) == 0
    streams = capsys.readouterr()
    assert "Done. Full report saved." in streams.err
    assert "Matched 3" in streams.out and "08:01 / 40:02" in streams.out and "omitted" in streams.out
    with gzip.open(path, "rt") as f:
        assert json.load(f)["joint_hla"]["review_loci"] == ["HLA-B"]
    assert main([*args, "--quiet"]) == 0
    assert capsys.readouterr() == ("", "")


def test_mixture_block_and_rank_rechecks_are_visible():
    report = dict(
        specimens=[{}],
        runs=[{}, {}],
        review_required=True,
        status_counts={"review": 1},
        pairs=[dict(flags=["dna_mixture_signal"])],
        joint_hla=dict(status="blocked_identity", loci={}),
    )
    message = summary("patient", report)
    assert "Possible DNA mixture" in message and "blocked identity" in message
    assert "Provisional calls" not in message
    locus = dict(status="pair", calls=["HLA-B*01:02", "HLA-B*02:03"], gap=0.2, evidence_tie=False)
    rank = dict(assay="wgs", platform="ont", loci={"HLA-B": locus})
    locus["ont_extension"] = dict(changed=True, calls=["x", "y"])
    message = summary("rank-hla", rank)
    assert "01:02 / 02:03" in message and "yes" in message and "extension suggests x / y" in message
    del locus["ont_extension"]
    locus["realignment"] = dict(status="revised", calls=["x", "z"])
    assert "recheck suggests x / z" in summary("rank-hla", rank)


def test_progress_throttles_marker_updates(monkeypatch):
    times = iter([1, 2, 6, 6.5, 11])
    monkeypatch.setattr("flyby.patient.monotonic", lambda: next(times))
    messages = []
    update = _marker_updates(messages.append, 2, 3, 400)
    for n in (2, 10, 30, 85):
        update(n)
    assert messages == ["  Library 2/3  10/400 markers checked", "  Library 2/3  85/400 markers checked"]


def test_error_does_not_claim_success_or_mix_output(capsys, tmp_path):
    with pytest.raises(SystemExit) as exc:
        main(["patient", "--progress", "--manifest", str(tmp_path / "absent"), "--sites-vcf", "none"])
    assert exc.value.code == 2
    streams = capsys.readouterr()
    assert streams.out == "" and "absent" in streams.err
    assert "Traceback" not in streams.err and "Done." not in streams.err
