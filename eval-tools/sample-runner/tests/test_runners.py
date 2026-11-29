"""Locks, the runners' processes, and the joining of the raw reads."""

import gzip
import os
import subprocess

from sample_runner import locks
from sample_runner.settings import PACKAGE
from sample_runner.stop import is_runner, sample_of


def test_a_lock_is_claimed_once(tmp_path, monkeypatch):
    monkeypatch.setattr(locks, "CHECK_SECONDS", 0)
    out = str(tmp_path)
    assert locks.claim(out, "runA/barcode01") == locks.FREE
    assert locks.live_locks(out) == {"runA/barcode01"}
    assert locks.claim(out, "runA/barcode01") == locks.BUSY
    locks.release(out, "runA/barcode01")
    assert locks.live_locks(out) == set()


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
