#!/usr/bin/env python3
"""Tests of the classes of a difference, the shift test and its
Benjamini-Hochberg correction (scripts/attribution.py).
"""

import os
import sys

import numpy as np
import pandas as pd

sys.path.insert(0, os.path.join(os.path.dirname(__file__), "..", "scripts"))
from attribution import (bh_adjust, classify, correct_shifts,  # noqa: E402
                         shift_test)


def test_bh_matches_r():
  # R 4.4: p.adjust(p, "BH")
  p = [0.001, 0.008, 0.039, 0.041, 0.042, 0.06, 0.074, 0.205, 0.5, 0.042]
  r = [0.01, 0.04, 0.07, 0.07, 0.07, 0.0857142857142857, 0.0925,
       0.227777777777778, 0.5, 0.07]
  assert np.allclose(bh_adjust(p), r, rtol=1e-12, atol=0)


def test_bh_keeps_nan_out_of_the_count():
  q = bh_adjust([0.01, np.nan, 0.02])
  assert np.isnan(q[1])
  assert np.allclose(q[[0, 2]], [0.02, 0.02])
  assert np.isnan(bh_adjust([np.nan])).all()


def test_shift_test():
  kept = {"A": 900, "C": 0, "G": 100, "T": 0}
  assert shift_test(kept, {"A": 500, "C": 0, "G": 500, "T": 0}, "G") < 1e-50
  assert shift_test(kept, {"A": 9, "C": 0, "G": 1, "T": 0}, "G") > 0.5
  assert shift_test(kept, {"A": 0, "C": 0, "G": 0, "T": 0}, "G") is None


def test_correct_shifts_family_and_order():
  d = pd.DataFrame({
      "class": ["majority", "threshold", "majority", "breakpoint",
                "threshold"],
      "kind": ["substitution", "ambiguity_gone", "plain_only",
               "substitution", "ambiguity_appeared"],
      "shift_p": ["0.001", "0.02", "0.0001", "0.0001", ""],
      "minority_left_out": [0.1] * 5,
  }, index=[0, 0, 1, 1, 2])  # duplicate labels, as after pd.concat
  out = correct_shifts(d)
  cols = list(out.columns)
  assert cols[cols.index("shift_p") + 1:cols.index("shift_p") + 3] == [
      "shift_q", "shift_beyond_noise"]
  # family: rows 0 and 1 only (row 4 has no test); m = 2
  assert list(out.shift_q) == ["0.002", "0.02", "", "", ""]
  assert list(out.shift_beyond_noise) == [True, False, "", "", ""]


def _row(kind, **kw):
  r = {"kind": kind, "support_a": 500, "support_b": 400, "amended_a": "A",
       "amended_b": "G", "crosses_min_ambig": False,
       "variant_called_a": True, "variant_called_b": True,
       "deletion_reads_allele": "", "majority_b": "G", "plain_a": "A",
       "minority_left_out": "", "minority_deletion_reads": "",
       "left_out_differs": False}
  r.update(kw)
  return r


def test_classify_every_kind():
  assert classify(_row("substitution"), None) == "majority"
  assert classify(_row("substitution", support_b=49), None) == "coverage"
  assert classify(_row("support_lost", amended_b="N"), None) == "coverage"
  assert classify(_row("indel"), 5) == "breakpoint"
  assert classify(_row("long_indel"), None) == "di_assembled"
  # a code that changes with no allele crossing 0.20 and the minority
  # allele called in both: another allele was called in one run only
  assert classify(_row("ambiguity_changed", amended_a="H",
                       amended_b="Y"), None) == "threshold"
  assert classify(_row("length", amended_a="-"), None) == "end_extended"


if __name__ == "__main__":
  tests = [f for n, f in sorted(globals().items()) if n.startswith("test_")]
  for t in tests:
    t()
    print(f"ok  {t.__name__}")
  print(f"{len(tests)} tests passed")
