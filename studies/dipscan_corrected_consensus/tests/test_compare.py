#!/usr/bin/env python3
"""Tests of the comparison of the arms (scripts/compare_arms.py) and of the
labels (scripts/compare_labels.py) on toy sequences."""

import os
import random
import sys

HERE = os.path.dirname(__file__)
sys.path.insert(0, os.path.join(HERE, "..", "scripts"))
from alignment import runs  # noqa: E402
from compare_arms import compare_segment, kind  # noqa: E402
from compare_labels import deletions, matches, published  # noqa: E402

random.seed(11)
BASE = "".join(random.choice("ACGT") for _ in range(500))


def change(seq, pos, new):
  return seq[:pos - 1] + new + seq[pos:]


def test_kind():
  assert kind("A", "A") is None
  assert kind("A", "N") == "to_n"
  assert kind("A", "-") == "to_gap"
  assert kind("A", "R") == "to_mixed"
  assert kind("A", "G") == "to_base"
  assert kind("N", "G") == "from_n"
  assert kind("R", "A") == "from_mixed"


def test_two_corrections():
  other = "A" if BASE[99] != "A" else "C"
  dipscan = change(change(BASE, 100, "N"), 200, "N")
  after = change(change(BASE, 100, other), 300, "N")
  row, positions = compare_segment(
      "s", "PB1", {"irma_before": BASE, "dipscan": dipscan,
                   "irma_after": after})
  assert row["changed_dipscan"] == 2 and row["to_n_dipscan"] == 2
  assert row["changed_irma_after"] == 2 and row["to_base_irma_after"] == 1
  assert row["both_different"] == 1      # column 100: N against a base
  assert row["only_dipscan"] == 1        # column 200
  assert row["only_after"] == 1          # column 300
  assert row["both_same"] == 0
  assert [p["position"] for p in positions] == [100, 200, 300]


def test_the_same_correction_in_both_arms():
  cons = change(BASE, 50, "N")
  row, _ = compare_segment("s", "PA", {"irma_before": BASE, "dipscan": cons,
                                        "irma_after": cons})
  assert row["both_same"] == 1 and row["both_different"] == 0


def test_long_gap_and_missing_arm():
  gapped = BASE[:150] + BASE[250:]
  row, _ = compare_segment("s", "PA", {"irma_before": BASE,
                                        "dipscan": gapped,
                                        "irma_after": None})
  assert row["long_gap_columns_dipscan"] >= 98
  assert row["changed_irma_after"] == 0 and row["length_irma_after"] == 0


def test_deletions_against_the_reference():
  cons = BASE[:99] + BASE[399:]            # reference 100-399 deleted
  found = deletions(BASE, cons)
  assert len(found) == 1 and abs(found[0][0] - 100) <= 2
  assert deletions(BASE, BASE) == []
  assert deletions(BASE, "NNN") is None
  assert matches(found, published("98-401,5-9")) == 1
  assert matches(found, published("")) == 0


def test_runs():
  assert runs([1, 2, 3, 7, 8, 10]) == [(1, 3), (7, 8), (10, 10)]


if __name__ == "__main__":
  for name, f in list(globals().items()):
    if name.startswith("test_"):
      f()
      print("ok", name)
