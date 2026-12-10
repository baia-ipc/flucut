"""Tests of the scores of the reference set performance, on toy input."""

import os
import sys

import pandas as pd

sys.path.insert(0, os.path.join(os.path.dirname(__file__), "..", "scripts"))

import combine  # noqa: E402
import end_scores  # noqa: E402
import make_truth  # noqa: E402
import marker_tables  # noqa: E402
import score  # noqa: E402
import set_differences  # noqa: E402
import subtype_tables  # noqa: E402

REPORTED = ["firm", "confirm"]


def test_rates():
  r = score.rates(8, 2, 2, 88)
  assert r["tpr"] == 0.8
  assert r["fpr"] == 2 / 90
  assert r["precision"] == 0.8
  assert score.rates(0, 0, 0)["tpr"] is None
  assert score.rates(1, 1, 1)["fpr"] is None


def test_subtype_outcome():
  assert score.subtype_outcome("H3", "H3") == "correct"
  assert score.subtype_outcome("H3", "H1") == "wrong"
  assert score.subtype_outcome("H3", "") == "not located"
  assert score.subtype_outcome("", "H3") == "no truth"


def test_value_matches_allows_a_set_of_residues():
  assert score.positions("Q[HR]G") == ["Q", "HR", "G"]
  assert score.value_matches("Q[HR]G", "QRG")
  assert not score.value_matches("Q[HR]G", "QSG")
  assert not score.value_matches("E", "EK")


def test_marker_outcome():
  def out(truth, value, verdict="firm"):
    return score.marker_outcome(truth, value, verdict, REPORTED)
  assert out("D", "D") == "TP"
  assert out("D", "Q") == "FP"
  assert out("D", "D", "too few reads") == "FN"
  assert out("D", "") == "FN"
  assert out("not placeable", "D") == "no truth"
  assert score.count_outcomes(["TP", "TP", "FN", "no truth"]) == {
      "TP": 2, "FP": 0, "FN": 1}
  assert score.marker_rates({"TP": 2, "FP": 1, "FN": 1}) == {
      "correct_share": 0.5, "precision": 2 / 3}


def ends(rows):
  return pd.DataFrame(rows, columns=["end", "flucut", "mapping", "ends"])


def test_end_counts_and_rates():
  table = ends([
      ("5'", "internal", "internal", 6), ("5'", "terminal", "internal", 2),
      ("5'", "internal", "terminal", 1), ("5'", "terminal", "terminal", 90),
      ("5'", "not located", "internal", 1),
      ("5'", "internal", "undetermined", 5),
      ("3'", "terminal", "terminal", 50)])
  c = end_scores.counts_of(table, "5'", "internal")
  assert (c["tp"], c["fp"], c["fn"], c["tn"]) == (6, 1, 3, 90)
  both = end_scores.counts_of(table, end_scores.BOTH, "terminal")
  assert (both["tp"], both["fp"], both["fn"]) == (140, 2, 1)
  rows = end_scores.score_rows("builtin", [table], ["run1"])
  internal = [r for r in rows if r[1] == "5'" and r[2] == "internal"][0]
  assert internal[3:7] == [6, 1, 3, 90]
  assert abs(internal[7] - 6 / 9) < 1e-12


def test_not_located_shares():
  table = ends([("5'", "not located", "terminal", 2),
                ("5'", "terminal", "terminal", 6),
                ("5'", "not located", "undetermined", 2)])
  table.loc[len(table)] = ["5'", "not located", "not influenza", 10]
  row = [r for r in end_scores.call_rows("s", [table]) if r[1] == "5'"][0]
  assert row[2:6] == [20, 10, 8, 2]
  assert row[6] == 0.7 and row[7] == 0.2 and row[8] == 0.25


def test_difference_rows_say_which_set_the_mapping_agrees_with():
  table = pd.DataFrame(
      [("5'", "terminal", "internal", "internal", 4),
       ("5'", "terminal", "internal", "terminal", 1),
       ("5'", "terminal", "internal", "no primer", 1),
       ("5'", "terminal", "internal", "undetermined", 2),
       ("5'", "terminal", "terminal", "terminal", 50)],
      columns=["end", "first", "other", "mapping", "ends"])
  (row,) = end_scores.difference_rows(table, "builtin", "irma_panel")
  assert row[4:] == [8, 1, 4, 1, 2]


def test_tool_truth_drops_unreadable_positions():
  rows = [{"tool": "FluMut", "flucut_source": "reads", "sample": "s",
           "marker": "PB2-627", "tool_value": "?", "frameshift_before": "1"},
          {"tool": "FluMut", "flucut_source": "consensus", "sample": "s",
           "marker": "PB2-627", "tool_value": "E", "frameshift_before": "0"},
          {"tool": "Nextclade", "flucut_source": "reads", "sample": "s",
           "marker": "HA-226-228", "tool_value": "QSG",
           "frameshift_before": "0"},
          {"tool": "FluMut", "flucut_source": "reads", "sample": "s",
           "marker": "PB2-701", "tool_value": "D", "frameshift_before": ""}]
  out = make_truth.tool_truth(rows)
  assert [r[:3] for r in out] == [["s", "PB2-627", "not placeable"],
                                  ["s", "PB2-701", "D"]]
  assert [r[5] for r in out] == ["1", "0"]


def marker_row(sample, name, marker, expected, called, verdict, fs="0"):
  outcome = score.marker_outcome(expected, called, verdict, REPORTED)
  shown = called if verdict in REPORTED else ""
  return [sample, name, marker, expected, called, verdict, outcome, fs, shown]


def test_marker_summary_pools_the_markers_and_splits_frameshifts():
  rows = [marker_row("a", "s", "PB2-701", "D", "D", "firm"),
          marker_row("b", "s", "PB2-701", "D", "Q", "firm", "1"),
          marker_row("a", "s", "M2-31", "S", "", "too few reads"),
          marker_row("a", "s", "NS1-tail", "X", "X", "firm")]
  out = {(r[1], r[2]): r for r in marker_tables.summary_rows("s", rows)}
  assert out[("all", "all")][3:7] == [3, 1, 1, 1]
  assert out[("all", "no_frameshift")][3:7] == [2, 1, 0, 1]
  assert out[("all", "frameshift")][3:7] == [1, 0, 1, 0]
  assert out[("NS1-tail", "all")][4] == 1


def test_marker_differences_name_the_set_that_is_right():
  rows = []
  for name, value in (("builtin", "D"), ("irma_panel", "Q")):
    for sample, truth in (("a", "Q"), ("b", "D"), ("c", "K"), ("d", "x")):
      rows.append(dict(zip(marker_tables.CALL_HEADER,
                           marker_row(sample, name, "PB2-701",
                                      "not placeable" if truth == "x"
                                      else truth, value, "firm"))))
  out = set_differences.differences(rows, "builtin")
  assert [(r[0], r[10]) for r in out] == [
      ("a", "irma_panel"), ("b", "builtin"), ("c", "neither"),
      ("d", "no truth")]
  table = [dict(zip(set_differences.HEADER, r)) for r in out]
  (row,) = combine.difference_rows("g", table)
  assert row[1:] == ["PB2-701", "D", "Q", 4, 1, 1, 1, 1]


def test_subtype_and_reference_counts():
  expected = {"ha": "H5", "na": "N1"}
  summary = {"ha": "H5", "na": None, "segments": [
      {"gene": "HA", "number": 4, "reference": "r1", "reference_segment": 4,
       "reference_ha": "H5", "reference_na": "N1"},
      {"gene": "NA", "number": 6, "reference": "r2", "reference_segment": 4,
       "reference_ha": "", "reference_na": ""},
      {"gene": "PB2", "number": 1, "reference": "", "reference_segment": "",
       "reference_ha": "", "reference_na": ""}]}
  call = subtype_tables.subtype_rows("s1", "builtin", expected, summary)
  assert call[4] == "correct" and call[7] == "not located"
  refs = subtype_tables.reference_rows("s1", "builtin", expected, summary)
  assert [r[6] for r in refs] == ["right", "wrong", ""]
  assert [r[9] for r in refs] == ["right", "unknown", ""]
  row = subtype_tables.summarise("builtin", [call], refs)
  assert row[1:6] == [1, 2, 1, 0, 1]
  assert row[12:] == [2, 1, 1, 2, 1, 0, 1]
