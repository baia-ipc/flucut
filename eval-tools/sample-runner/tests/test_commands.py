"""The command of the package starts: its options parse and its
imports resolve."""

import os
import subprocess
import sys

HERE = os.path.dirname(os.path.abspath(__file__))


def test_command_shows_its_usage():
    path = os.path.join(HERE, "..", "sample-runner")
    done = subprocess.run([sys.executable, path, "--help"],
                          capture_output=True, text=True)
    assert done.returncode == 0, done.stderr
    assert "Usage:" in done.stdout


def test_dry_run_lists_the_steps(dataset, tmp_path):
    path = os.path.join(HERE, "..", "sample-runner")
    done = subprocess.run([sys.executable, path, "run", "-n", dataset,
                           str(tmp_path / "out")],
                          capture_output=True, text=True)
    assert done.returncode == 0, done.stderr
    assert "2 samples, 22 steps to do" in done.stdout
    assert not (tmp_path / "out").exists()
