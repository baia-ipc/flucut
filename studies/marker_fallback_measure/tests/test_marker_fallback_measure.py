"""Tests of the scoring of marker calls and of the changes between two
flucut builds."""

import os
import sys

sys.path.insert(0, os.path.join(os.path.dirname(__file__), "..", "scripts"))

import compare_builds as cb  # noqa: E402
import score_calls as sc  # noqa: E402


def row(build, value, truth, firm=True, marker="PB2-701", sample="s1",
        frameshift="no"):
  return sc.call(build, "d", "flumut", sample, marker, truth, value,
                 "firm" if firm else "too few reads", firm, frameshift)


def test_classify():
  assert sc.classify(True, "D", "D") == "TP"
  assert sc.classify(True, "N", "D") == "FP"
  assert sc.classify(False, "D", "D") == "FN"
  assert sc.classify(False, "", "") == "TN"
  assert sc.classify(True, "D", "") == "no_truth"
  # a match decided by the tool's own comparison
  assert sc.classify(True, "D", "[DN]", match=True) == "TP"


def test_fill_missing_takes_truth_of_another_build():
  rows = [row("V1", "D", "D")]
  filled = sc.fill_missing(rows, ["V0", "V1"])
  added = [r for r in filled if r["build"] == "V0"]
  assert len(added) == 1
  assert added[0]["class"] == "FN" and added[0]["truth"] == "D"


def test_changes_are_named():
  calls = [row("V1", "", "D", firm=False), row("V2", "D", "D"),
           row("V1", "", "N", firm=False, marker="M2-31"),
           row("V2", "S", "N", marker="M2-31"),
           row("V1", "E", "K", marker="PB2-627"),
           row("V2", "K", "K", marker="PB2-627"),
           row("V1", "K", "K", marker="PA-38"),
           row("V2", "K", "K", marker="PA-38")]
  changes = cb.change_rows(calls, "V1", "V2")
  named = {c["marker"]: c["change"] for c in changes}
  assert named == {"PB2-701": "gained", "M2-31": "new error",
                   "PB2-627": "corrected"}


def test_counts_split_subsets_and_not_firm():
  calls = [row("V1", "D", "D"), row("V1", "D", "D", firm=False,
                                    sample="s2", frameshift="yes")]
  counts = {(c["marker"], c["subset"]): c for c in cb.count_rows(calls)}
  every = counts[("all", "all")]
  assert (every["TP"], every["FN"], every["not_firm"]) == (1, 1, 1)
  assert counts[("all", "no_frameshift")]["calls"] == 1


def test_influenza_b_calls_are_wrong():
  firm = sc.as_type_b(row("V2", "N", "T", marker="M2-31"))
  assert firm["class"] == "FP" and firm["truth"] == ""
  assert firm["dataset"] == "d_influenza_b"
  public = sc.as_type_b({**row("V2", "N", "T"), "dataset": "x_influenza_a"})
  assert public["dataset"] == "x_influenza_b"
  none = sc.as_type_b(row("V2", "", "T", firm=False, marker="M2-31"))
  assert none["class"] == "TN"
