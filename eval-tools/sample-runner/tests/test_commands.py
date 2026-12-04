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


def test_runners_on_hosts_start_in_the_background(dataset, tmp_path):
    """--on returns after starting each host's runner: a stand-in for
    ssh runs the remote command locally, with its output captured as ssh
    would carry it back, and a runner that keeps running (setsid stands
    in for it, sleeping) must not hold that output open."""
    bin_dir = tmp_path / "bin"
    bin_dir.mkdir()
    ssh = bin_dir / "ssh"
    ssh.write_text('#!/bin/bash\n'
                   'exec bash -c "setsid() { sleep 15; }; ${@: -1}"\n')
    ssh.chmod(0o755)
    env = dict(os.environ, PATH=f"{bin_dir}:{os.environ['PATH']}")
    path = os.path.join(HERE, "..", "sample-runner")
    done = subprocess.run([sys.executable, path, "run", "-n", "--on",
                           "host1,host2", dataset, str(tmp_path / "out")],
                          capture_output=True, text=True, env=env,
                          timeout=10)
    assert done.returncode == 0, done.stderr
    assert "runner started on host1" in done.stdout
    assert "runner started on host2" in done.stdout
