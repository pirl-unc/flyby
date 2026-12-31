import argparse
import os
import subprocess
import sys

import pytest

from flyby.cli import build_parser, main


def test_all_commands_have_option_descriptions():
    def walk(parser):
        for action in parser._actions:
            if action.option_strings:
                assert action.help, (parser.prog, action.option_strings)
            if isinstance(action, argparse._SubParsersAction):
                for child in action.choices.values():
                    walk(child)

    walk(build_parser())


def test_discovery_and_usage_errors(capsys):
    assert main([]) == 0
    assert "run" in capsys.readouterr().out
    with pytest.raises(SystemExit) as exc:
        main(["undefined"])
    assert exc.value.code == 2
    with pytest.raises(SystemExit) as exc:
        main(["run"])
    assert exc.value.code == 2


def test_help_is_lightweight_and_plain():
    code = """
import sys
from flyby.cli import main
try:
    main(["run", "--help"])
finally:
    assert not {"numpy", "datacache", "pirlygenes", "flyby.pipeline"}.intersection(sys.modules)
"""
    out = subprocess.check_output(
        [sys.executable, "-c", code], text=True, env=dict(os.environ, NO_COLOR="1", TERM="dumb")
    )
    assert "--output-dir" in out and "\x1b" not in out
