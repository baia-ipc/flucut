"""Tests of the read-by-read comparison and its sums."""

import os
import sys

sys.path.insert(0, os.path.join(os.path.dirname(__file__), "..", "scripts"))

import compare_trimmed as ct  # noqa: E402
import sum_by_group  # noqa: E402

A = ct.TERMINI["A"]


def test_with_truth():
  read = "GGGAGCAAAAGCAGGTTTTTTTTTTCCC"
  labels = "fff" + "p" * 12 + "T" * 10 + "fff"
  pieces_a = {"r": [read[3:25]]}          # terminus and template
  pieces_b = {"r": [read[15:25]]}         # template only
  c, rows = ct.compare([("r", read)], pieces_a, pieces_b, {"r": labels},
                       160, A)
  assert c["reads_differ"] == 1
  assert c["removed_terminus"] == 12 and c["removed_template"] == 0
  assert c["kept_terminus"] == 0
  assert rows[0][:4] == ["r", str(len(read)), "22", "10"]


def test_without_truth():
  template = "TTGACCTTAGGCATCGATCCGATTAC" * 3
  read = "NNNN" + "AGCAAAAGCAGG" + template
  start = 4 + 12
  pieces_a = {"r": [read[4:]]}            # terminus kept
  pieces_b = {"r": [read[start:]]}        # terminus removed
  c, _ = ct.compare([("r", read)], pieces_a, pieces_b, None, 160, A)
  assert c["removed_terminus"] == 12
  assert c["removed_template"] == 0
  # a piece missing from its read is "not found"
  c, _ = ct.compare([("r", read)], {"r": ["ACGTACGTACGTAAA"]}, pieces_b,
                    None, 160, A)
  assert c["not_found"] == 1


def test_identical_and_unwritten():
  c, rows = ct.compare([("r", "ACGTACGT"), ("s", "ACGT")],
                       {"r": ["CGTA"], "s": ["ACGT"]}, {"r": ["CGTA"]},
                       None, 160, A)
  assert c["reads_differ"] == 1 and c["only_a"] == 1 and c["only_b"] == 0
  assert len(rows) == 1 and rows[0][0] == "s"


def test_sum_by_group():
  header = ["group", "label", "reads_in", "reads_differ"]
  rows = [["x", "f1", "10", "1"], ["x", "f2", "30", "3"], ["y", "f3", "5", "0"]]
  out = sum_by_group.sum_by_group(header, rows)
  assert out[0] == ["group", "files", "reads_in", "reads_differ",
                    "reads_differ_share"]
  assert out[1] == ["x", "2", "40", "4", "0.1000"]
  assert out[2] == ["y", "1", "5", "0", "0.0000"]
