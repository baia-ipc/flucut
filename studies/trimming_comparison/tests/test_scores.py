"""Tests of the scores by kind of read, the summary and its table."""

import os
import sys

sys.path.insert(0, os.path.join(os.path.dirname(__file__), "..", "scripts"))

import kept_by_kind  # noqa: E402
import references_used  # noqa: E402
import summarise_scores as ss  # noqa: E402
import summary_table  # noqa: E402


def test_kept_by_kind():
  inputs = {"r1": "AAAACCCCGTGT", "r2": "TTTTACGTACGT"}
  truth = {"r1": ("internal", "iiiiTTTTffff"), "r2": ("full", "pppTTTTTTTTT")}
  # r1 written in two pieces (one on the other strand), r2 not at all
  written = [("r1_1", "AACC"), ("r1_2", "ACACG")]
  parts = kept_by_kind.kept_parts(inputs, written)
  assert parts == {"r1": [(2, 6), (7, 12)]}
  assert kept_by_kind.by_kind(truth, parts) == [
      ("full", [1, 0, 0, 0]), ("internal", [1, 1, 4, 2])]


def test_references_used():
  assert references_used.references_used(
      {"references": {"file": "/x/refs.fasta"}}) == "/x/refs.fasta"
  assert references_used.references_used({"references": None}) is None


def rows():
  scores = [{"label": f"g{g}_s{s}:{arm}", "reads_out": str(10 + s),
             "template_removed": str(s * (arm != "untrimmed"))}
            for g in (1, 2) for s in (1, 2)
            for arm in ("untrimmed", "b", "a")]
  kinds = [{"sample": f"g{g}_s{s}", "arm": arm, "kind": k,
            "primer_not_template_in": "10", "primer_not_template_kept": "1"}
           for g in (1, 2) for s in (1, 2) for arm in ("a", "b")
           for k in ("full", "internal")]
  samples = {f"g{g}_s{s}": {"genome": f"g{g}", "seed": str(s),
                            "rate": "0.1" if g == 1 else "0.05"}
             for g in (1, 2) for s in (1, 2)}
  return scores, kinds, samples


def test_summary_rows_and_order():
  scores, kinds, samples = rows()
  measures = ["reads_out", "template_removed", "primer_not_template_kept",
              "primer_not_template_removed_share"]
  out = ss.summary_rows(scores, kinds, samples, ["rate", "seed"], measures)
  out.sort(key=ss.ordering(out, ["rate", "seed"], "seed",
                           ["untrimmed", "b", "a"]))
  # numerically by rate, then the arm in the settings' order, then seed
  assert [(r["rate"], r["arm"], r["seed"]) for r in out[:4]] == [
      ("0.05", "untrimmed", "1"), ("0.05", "untrimmed", "2"),
      ("0.05", "b", "1"), ("0.05", "b", "2")]
  first = out[2]
  assert first["primer_not_template_kept"] == 2
  assert first["primer_not_template_removed_share"] == 0.9
  assert out[0]["primer_not_template_kept"] is None
  assert ss.text(None) == "NA"
  cond = ss.by_condition(out, ["rate", "seed"], "seed", measures)
  b = [c for c in cond if c["rate"] == "0.05" and c["arm"] == "b"][0]
  assert b["replicates"] == 2
  assert b["template_removed_mean"] == 1.5
  assert b["template_removed_min"] == 1 and b["template_removed_max"] == 2


def test_table():
  conditions = [
      {"genome": "g1", "rate": "0.01", "arm": "a", "replicates": "5",
       "x_mean": "1499.6", "x_min": "1000", "x_max": "2000"},
      {"genome": "g1", "rate": "0.1", "arm": "a", "replicates": "5",
       "x_mean": "2", "x_min": "1", "x_max": "3"}]
  summary = [{"genome": "g1", "rate": "0.01", "seed": "1", "arm": arm,
              "x": "1"} for arm in ("a", "b")]
  scores = [{"reads_in": "3200"}]
  samples = [{"sample": "s1", "genome": "g1", "strain": "B/X/1/2000"}]
  settings = {
      "summary": {"columns": ["genome", "rate", "seed"], "measures": ["x"]},
      "table": {
          "caption": "${reads} reads, ${replicates} seeds, ${same} of "
                     "${compared}; \\texttt{a}",
          "same": ["a", "b"], "group": "genome",
          "group_label": "${strain}",
          "rows": [{"column": "rate", "format": "percent",
                    "head": ["error", "rate"]}],
          "cells": [{"arm": "a", "measure": "x", "head": ["x", "of a"]}]}}
  lines = summary_table.table(conditions, summary, scores, samples,
                              settings)
  assert lines[1] == ("\\caption{3,200 reads, 5 seeds, 1 of 1; "
                      "\\texttt{a}}")
  assert lines[3] == "\\begin{tabular}{lr}"
  assert "\\multicolumn{2}{l}{B/X/1/2000} \\\\" in lines
  assert "1\\% & 1,500 (1,000--2,000) \\\\" in lines
  assert "10\\% & 2 (1--3) \\\\" in lines
