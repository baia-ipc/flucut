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


def fake_ssh(tmp_path, body):
    """The environment with an ssh that runs <body>; the host is $host
    and the remote command $remote."""
    bin_dir = tmp_path / "bin"
    bin_dir.mkdir(exist_ok=True)
    ssh = bin_dir / "ssh"
    ssh.write_text('#!/bin/bash\nhost=${@: -2:1}; remote=${@: -1}\n'
                   f'{body}\n')
    ssh.chmod(0o755)
    return dict(os.environ, PATH=f"{bin_dir}:{os.environ['PATH']}")


def run_on(dataset, tmp_path, env, *options, command="run"):
    path = os.path.join(HERE, "..", "sample-runner")
    return subprocess.run(
        [sys.executable, path, command, *options, "--on", "host1,host2",
         dataset, str(tmp_path / "out")],
        capture_output=True, text=True, env=env, timeout=10)


def test_runners_on_hosts_start_in_the_background(dataset, tmp_path):
    """--on returns after starting each host's runner: a stand-in for
    ssh runs the remote command locally, with its output captured as ssh
    would carry it back, and a runner that keeps running (setsid stands
    in for it, sleeping) must not hold that output open."""
    env = fake_ssh(tmp_path, 'exec bash -c "setsid() { sleep 15; }; '
                             '$remote"')
    done = run_on(dataset, tmp_path, env)
    assert done.returncode == 0, done.stderr
    assert "runner started on host1" in done.stdout
    assert "runner started on host2" in done.stdout


def test_dry_run_on_hosts_starts_nothing(dataset, tmp_path):
    called = tmp_path / "called"
    env = fake_ssh(tmp_path, f'echo "$host" >> {called}')
    done = run_on(dataset, tmp_path, env, "-n")
    assert done.returncode == 0, done.stderr
    assert not called.exists()
    assert "host1: would run:" in done.stdout
    assert "host2: would run:" in done.stdout
    assert "runner started" not in done.stdout


def test_a_failing_host_does_not_stop_the_others(dataset, tmp_path):
    started = tmp_path / "started"
    env = fake_ssh(tmp_path, f'[ "$host" = host1 ] && exit 255\n'
                             f'echo "$host" >> {started}')
    done = run_on(dataset, tmp_path, env)
    assert done.returncode != 0
    assert started.read_text().split() == ["host2"]
    assert "runner started on host2" in done.stdout
    assert "host1: ssh failed" in done.stderr
    assert "failed on host1" in done.stderr
