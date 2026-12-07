"""Tests of the reading of flucut's summary, the outcomes and the
summary tables."""

import json
import os
import sys

sys.path.insert(0, os.path.join(os.path.dirname(__file__), "..", "scripts"))

import compare  # noqa: E402
import flucut_calls as fc  # noqa: E402
import summaries  # noqa: E402


def summary(subtype="H3N2", markers=None, reads=None, cleavage=None):
  return {"all": {
      "reads": {"in": 100},
      "sample": {"subtype": subtype, "subtype_reads": reads},
      "markers": markers or [],
      "cleavage_site": cleavage or {}}}


def test_split_subtype():
  assert fc.split_subtype("H3N2") == ("H3", "N2")
  assert fc.split_subtype("H10N8") == ("H10", "N8")
  assert fc.split_subtype("B") == ("B", "B")
  assert fc.split_subtype("none") == (None, None)
  assert fc.split_subtype("H5") == ("H5", None)


def test_marker_without_a_value_is_not_called():
  m = {"name": "PB2-627", "value": None, "reads": 3,
       "verdict": "too few reads", "values": []}
  calls = fc.marker_calls(summary(markers=[m])["all"])
  assert calls["PB2-627"]["value"] is None
  assert calls["cleavage-site"]["value"] is None


def test_values_and_cleavage():
  m = {"name": "PA-38", "value": "I", "reads": 50, "verdict": "firm",
       "values": [{"value": "I", "share": 0.9}, {"value": "T", "share": 0.1}]}
  c = {"protein": "NVPSIQSR", "verdict": "firm", "reads": 40,
       "sites": [{"protein": "NVPSIQSR", "share": 1.0}]}
  calls = fc.marker_calls(summary(markers=[m], cleavage=c)["all"])
  assert calls["PA-38"]["values"] == {"I": 0.9, "T": 0.1}
  assert calls["cleavage-site"]["value"] == "NVPSIQSR"


def test_a_cleavage_site_which_is_unresolved_is_not_called():
  c = {"protein": "NVPSIQSR", "verdict": "unresolved", "reads": 40,
       "sites": []}
  assert fc.marker_calls(summary(cleavage=c)["all"])[
      "cleavage-site"]["value"] is None


def test_second_subtype_remark(tmp_path):
  reads = {"ha": {"second": "H1", "above_threshold": True},
           "na": {"second": "N1", "above_threshold": False}}
  path = tmp_path / "s.json"
  path.write_text(json.dumps(summary(reads=reads)))
  got = fc.read_summary(str(path))
  assert got["second_ha"] == (True, "H1")
  assert got["second_na"] == (False, "N1")
  assert (got["ha"], got["na"]) == ("H3", "N2")


def test_outcomes():
  o = compare.outcome
  assert o("K", "K") == "correct"
  assert o("K", "E") == "wrong"
  assert o("K", None) == "not called"
  assert o("not placeable", "K") == "not placeable"
  assert o("not placeable", None) == "not placeable"


def test_marker_rows_with_a_minor_genome():
  sample = {c: "x" for c in compare.SAMPLE_COLUMNS}
  calls = {"PA-38": {"value": "I", "reads": 50, "verdict": "firm",
                     "values": {"I": 0.9, "T": 0.1}}}
  expected = {"PA-38": {"expected": "I", "placement": "exact"},
              "M2-31": {"expected": "N", "placement": "exact"}}
  minor = {"PA-38": {"expected": "T"},
           "M2-31": {"expected": "not placeable"}}
  rows = compare.marker_rows(sample, calls, expected, minor)
  pa = dict(zip(compare.MARKER_COLUMNS, rows[0]))
  assert (pa["outcome"], pa["minor_expected"], pa["minor_share"]) == (
      "correct", "T", "0.1000")
  m2 = dict(zip(compare.MARKER_COLUMNS, rows[1]))
  assert (m2["called"], m2["outcome"], m2["minor_share"]) == (
      "", "not called", "")


def rows_of(depths):
  """marker rows of the series genomes at different numbers of pairs;
  depths is {pairs: [outcomes]}."""
  rows = []
  for pairs, outcomes in depths.items():
    for o in outcomes:
      rows.append({"marker": "M", "series": "yes", "factor": "depth",
                   "pairs": str(pairs), "read_length": "151",
                   "outcome": o})
  return rows


def test_smallest_complete_depth():
  rows = rows_of({1000: ["correct", "not called"],
                  5000: ["correct", "correct"],
                  20000: ["correct", "correct"]})
  assert summaries.smallest_complete(rows, "pairs", ["M"]) == {"M": 5000}
  rows = rows_of({1000: ["correct"], 5000: ["wrong"],
                  20000: ["correct"]})
  assert summaries.smallest_complete(rows, "pairs", ["M"]) == {"M": 20000}
  rows = rows_of({20000: ["not called"]})
  assert summaries.smallest_complete(rows, "pairs", ["M"]) == {"M": "none"}
  rows = rows_of({20000: ["not placeable"]})
  assert summaries.smallest_complete(rows, "pairs", ["M"]) == {
      "M": "not placeable"}


def test_counts():
  rows = [{"outcome": o} for o in
          ["correct", "correct", "wrong", "not called", "not placeable"]]
  assert summaries.counts(rows, "outcome") == [5, 2, 1, 1, 1]


def test_named_as():
  assert summaries.named_as("H1", "H1", "H3") == "major"
  assert summaries.named_as("H3", "H1", "H3") == "minor"
  assert summaries.named_as("H5", "H1", "H3") == "other"
