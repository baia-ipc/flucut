"""Tests of the reading of GNU time from the logs."""

import os
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))

import run_times  # noqa: E402

LOG = """\
something before
\tElapsed (wall clock) time (h:mm:ss or m:ss): 0:01:30
\tMaximum resident set size (kbytes): 2000000
\tElapsed (wall clock) time (h:mm:ss or m:ss): 1:00:02.5
\tMaximum resident set size (kbytes): 500000
"""


def test_last_timed_command(tmp_path):
  path = tmp_path / "flucut.log"
  path.write_text(LOG)
  assert run_times.timed(str(path)) == {"seconds": 3602.5,
                                        "peak_memory_gb": 0.5}


def test_missing_or_untimed(tmp_path):
  assert run_times.timed(str(tmp_path / "none.log")) is None
  (tmp_path / "x.log").write_text("no timing here\n")
  assert run_times.timed(str(tmp_path / "x.log")) is None


def test_raw_irma_log_elsewhere(tmp_path):
  here, there = tmp_path / "here", tmp_path / "there"
  here.mkdir()
  there.mkdir()
  (here / "flucut.log").write_text(LOG)
  (there / "irma_no_flucut.log").write_text(LOG)
  samples = tmp_path / "samples.tsv"
  samples.write_text(f"s1\t{here}\t{there}\n")
  run_times.main(str(samples), str(tmp_path / "a.tsv"), str(tmp_path / "b.tsv"))
  steps = (tmp_path / "a.tsv").read_text()
  assert "IRMA on the raw reads" in steps and "flucut" in steps
