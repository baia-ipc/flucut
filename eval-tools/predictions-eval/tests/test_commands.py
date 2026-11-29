"""The commands of the package start: their options parse and their
imports resolve."""

import os
import subprocess
import sys

import pytest

HERE = os.path.dirname(os.path.abspath(__file__))


@pytest.mark.parametrize("command", ["predictions-eval",
                                     "predictions-eval-overview"])
def test_command_shows_its_usage(command):
    path = os.path.join(HERE, "..", command)
    done = subprocess.run([sys.executable, path, "--help"],
                          capture_output=True, text=True)
    assert done.returncode == 0, done.stderr
    assert "Usage:" in done.stdout
