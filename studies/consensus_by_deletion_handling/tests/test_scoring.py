#!/usr/bin/env python3
"""Tests of the scoring of a consensus against the truth
(scripts/scoring.py).
"""

import os
import random
import sys
import tempfile

sys.path.insert(0, os.path.join(os.path.dirname(__file__), "..", "scripts"))
from scoring import outcome, score  # noqa: E402

random.seed(3)
TRUTH = ("AGCGAAAGCAGG" + "ATG" + "".join(random.choice("ACG")
                                         for _ in range(570))
         + "TAA" + "CCTTGTTTCTACT")


def _run(cons):
  d = tempfile.mkdtemp()
  os.makedirs(f"{d}/amended_consensus")
  with open(f"{d}/amended_consensus/s_3.fa", "w") as f:
    f.write(f">s_3\n{cons}\n")
  return d


def test_outcome():
  assert outcome("A", "A", "G") == "full base"
  assert outcome("G", "A", "G") == "DI base"
  assert outcome("R", "A", "G") == "mixed with the full base"
  assert outcome("Y", "A", "G") == "mixed without the full base"
  assert outcome("N", "A") == "N"
  assert outcome("-", "A") == "deleted"
  assert outcome(None, "A") == "not reached"


def test_score_counts_each_outcome():
  cons = list(TRUTH)
  di = "C" if TRUTH[99] != "C" else "G"
  cons[99] = di           # the DI base at position 100
  cons[199] = "N"         # masked
  del cons[300:330]       # a deletion of 30 bases, 301-330
  out, pos = score(_run("".join(cons)), 3, TRUTH, (280, 400), (301, 330),
                   [(100, TRUTH[99], di), (200, TRUTH[199], "A")])
  assert out["other_base"] == 1 and out["n"] == 1
  assert out["deleted"] == 30 and out["inserted"] == 0
  assert out["errors"] == 31
  # the 30 deleted columns lie 21-50 columns inside the stretch 280-400
  assert out["junction_errors"] == 30
  assert out["second_deletion_in_consensus"] is True
  assert pos == {100: "DI base", 200: "N"}
  assert out["frame"] == "full"


def test_score_exact_consensus():
  out, _ = score(_run(TRUTH), 3, TRUTH, (280, 400), None, [])
  assert out["errors"] == 0 and out["n"] == 0
  assert out["full_base"] == out["columns"]
  assert "second_deletion_in_consensus" not in out


if __name__ == "__main__":
  tests = [f for n, f in sorted(globals().items()) if n.startswith("test_")]
  for t in tests:
    t()
    print(f"ok  {t.__name__}")
  print(f"{len(tests)} tests passed")
