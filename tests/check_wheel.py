"""Smoke-test the installed console script from a directory outside the source tree."""

import os
import subprocess
import sys
import tempfile
from importlib.metadata import version
from pathlib import Path

import flyby
from flyby.references import _background, _cohorts

assert Path(flyby.__file__).is_relative_to(sys.prefix)
assert flyby.__version__ == version("flyby")
assert subprocess.check_output(["flyby", "--version"], text=True).strip() == f"flyby {flyby.__version__}"
for args in ([], ["--help"], ["run", "--help"]):
    assert "usage:" in subprocess.check_output(["flyby", *args], text=True)

assert len(_cohorts()[1]) >= 100
assert _background()[1].shape[1] == 2
with tempfile.TemporaryDirectory() as directory:
    # Some versions of datacache and mhcgnomes also install argcomplete.
    # Simulate an unavailable optional import without altering the environment.
    if "--completion" not in sys.argv:
        Path(directory, "sitecustomize.py").write_text("import sys\nsys.modules['argcomplete'] = None\n")
    expected = set(Path(directory).iterdir())
    for line, option in [
        ("flyby ru", "run"),
        ("flyby run --out", "--output-dir"),
        ("flyby run --segmentation-pen", "--segmentation-penalty"),
        ("flyby patient --joint-hla sh", "shared"),
        ("flyby rank-hla --prog", "--progress"),
    ]:
        output = Path(directory) / "candidates"
        output.write_text("")
        env = dict(
            os.environ,
            _ARGCOMPLETE="1",
            COMP_LINE=line,
            COMP_POINT=str(len(line)),
            _ARGCOMPLETE_STDOUT_FILENAME=str(output),
        )
        if "--completion" not in sys.argv:
            env.update(PYTHONPATH=directory, PYTHONDONTWRITEBYTECODE="1")
        subprocess.run(["flyby"], env=env, cwd=directory, check=True)
        assert (option in output.read_text()) == ("--completion" in sys.argv)
        assert set(Path(directory).iterdir()) == expected | {output}
