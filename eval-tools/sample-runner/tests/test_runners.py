"""Locks, the runners' processes, and the joining of the raw reads."""

import gzip
import os
import subprocess
import time

from sample_runner import locks
from sample_runner.settings import PACKAGE
from sample_runner.stop import is_runner, sample_of


def test_a_lock_is_claimed_once(tmp_path, monkeypatch):
    monkeypatch.setattr(locks, "CHECK_SECONDS", 0)
    out = str(tmp_path)
    assert locks.claim(out, "runA/barcode01") == locks.FREE
    assert locks.claim(out, "runA/barcode01") == locks.BUSY
    locks.release(out, "runA/barcode01")
    assert locks.claim(out, "runA/barcode01") == locks.FREE


def test_a_lock_of_a_dead_process_is_taken_over(tmp_path, monkeypatch):
    monkeypatch.setattr(locks, "CHECK_SECONDS", 0)
    out = str(tmp_path)
    dead = subprocess.Popen(["true"])
    dead.wait()
    assert locks.write_lock(out, "s", locks.HOST, dead.pid, "runner")
    assert locks.claim(out, "s") == locks.FREE


def fake_ssh(tmp_path, monkeypatch, body):
    """An ssh that runs <body> instead of connecting."""
    bin_dir = tmp_path / "bin"
    bin_dir.mkdir(exist_ok=True)
    ssh = bin_dir / "ssh"
    ssh.write_text(f"#!/bin/bash\n{body}\n")
    ssh.chmod(0o755)
    monkeypatch.setenv("PATH", f"{bin_dir}:{os.environ['PATH']}")


def test_a_process_on_another_host_is_alive_unless_ps_says_no(
        tmp_path, monkeypatch):
    fake_ssh(tmp_path, monkeypatch, "exit 0")
    assert locks._alive("other", 1)
    fake_ssh(tmp_path, monkeypatch, "exit 1")     # ps: no such process
    assert not locks._alive("other", 1)


def test_an_ssh_failure_leaves_the_process_alive(tmp_path, monkeypatch):
    fake_ssh(tmp_path, monkeypatch, "exit 255")
    assert locks._alive("other", 1)


def empty_lock(tmp_path, age):
    out = str(tmp_path)
    path = locks.lock_path(out, "s")
    os.makedirs(os.path.dirname(path))
    open(path, "w").close()
    stamp = time.time() - age
    os.utime(path, (stamp, stamp))
    return out, path


def test_a_lock_being_written_is_not_taken_over(tmp_path, monkeypatch):
    monkeypatch.setattr(locks, "CHECK_SECONDS", 0)
    out, path = empty_lock(tmp_path, 0)      # created, not yet written
    assert locks.claim(out, "s") == locks.BUSY
    assert os.path.exists(path)


def test_take_over_puts_back_a_young_empty_lock(tmp_path):
    out, path = empty_lock(tmp_path, 0)
    locks._take_over(path, None)
    assert os.path.exists(path)


def test_an_old_empty_lock_is_taken_over(tmp_path, monkeypatch):
    monkeypatch.setattr(locks, "CHECK_SECONDS", 0)
    out, path = empty_lock(tmp_path, 3600)
    assert locks.claim(out, "s") == locks.FREE


def test_runner_and_sample_of_a_command():
    assert is_runner("/env/python /x/sample-runner run -v d.yaml out")
    assert not is_runner("/env/python /x/sample-runner collect d.yaml o")
    samples = ["runA/barcode1", "runA/barcode10"]
    assert sample_of("cd out/runA/barcode10/irma && IRMA FLU-minion "
                     "../reads/runA_barcode10.fastq.gz x", samples) \
        == "runA/barcode10"
    assert sample_of("flucut -o out/runA/barcode1/flucut", samples) \
        == "runA/barcode1"
    assert sample_of("something else", samples) == ""


def test_join_reads_in_batch_order(tmp_path):
    folder = tmp_path / "barcode01"
    folder.mkdir()
    for n in (10, 2):
        with gzip.open(folder / f"x_{n}.fastq.gz", "wt") as handle:
            handle.write(f"@r{n}\nACGT\n+\nIIII\n")
    (folder / "x_3.fastq").write_text("@r3\nACGT\n+\nIIII\n")
    out = tmp_path / "joined.fastq.gz"
    subprocess.run([os.path.join(PACKAGE, "join_reads.sh"),
                    "minknow_fastq_pass", str(folder), str(out)],
                   check=True, capture_output=True)
    with gzip.open(out, "rt") as handle:
        names = [line for line in handle if line.startswith("@")]
    assert names == ["@r2\n", "@r3\n", "@r10\n"]
