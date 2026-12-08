#!/usr/bin/env python3
"""
The markers of each run against the truth.

Usage:
    marker_tables.py <settings.yaml> <work-dir> <results-dir>

Reads work/expected_markers.tsv (make_truth.py) and the summaries of
work/flucut/<set>/<sample>/. A marker is reported when its verdict is one
of `reported_verdicts` of settings.yaml. Writes

- marker_calls.tsv: per sample, set and marker, the truth, the value and
  the verdict of flucut, the outcome (TP, FP, FN, or no truth),
  `frameshift` (1: the consensus the truth was read from is shifted
  before the position) and `reported` (the value, empty where the verdict
  is not a reported one);
- marker_summary.tsv: per set and marker, and pooled over the markers
  (`all`: PB2-627, PB2-701, PA-38, NA-275, HA-226-228 and M2-31), the
  counts of the outcomes for all samples and for the samples without a
  frameshift before the position (`subset`: all, no_frameshift,
  frameshift), with the share of the truths read correctly and the
  precision.
"""

import os
import sys
from collections import defaultdict

import yaml

import runs
from score import count_outcomes, marker_outcome, marker_rates

CALL_HEADER = ["sample", "set", "marker", "expected", "called", "verdict",
               "outcome", "frameshift", "reported"]
SUMMARY_HEADER = ["set", "marker", "subset", "truths", "TP", "FP", "FN",
                  "correct_share", "precision"]
POOLED = "all"
# the markers of the pooled rows: the residues FluMut reads too, so that
# every dataset is pooled over the same markers (NA-stalk and PB1-F2 are
# not called from reads of at most 151 bases; NS1-tail and the cleavage
# site have a row of their own)
POOLED_MARKERS = {"PB2-627", "PB2-701", "PA-38", "NA-275", "HA-226-228",
                  "M2-31"}
SUBSETS = {"all": lambda f: True, "no_frameshift": lambda f: f != "1",
           "frameshift": lambda f: f == "1"}


def call_rows(name, truth, summary, reported):
  rows = []
  for t in truth:
    call = summary["markers"].get(t["marker"],
                                  {"value": None, "verdict": ""})
    value = call["value"] or ""
    shown = value if call["verdict"] in reported else ""
    rows.append([t["sample"], name, t["marker"], t["expected"], value,
                 call["verdict"],
                 marker_outcome(t["expected"], value, call["verdict"],
                                reported), t["frameshift"], shown])
  return rows


def summary_rows(name, rows):
  """The rows of marker_summary.tsv of one set."""
  by_marker = defaultdict(list)
  for r in rows:
    by_marker[r[2]].append(r)
    if r[2] in POOLED_MARKERS:
      by_marker[POOLED].append(r)
  out = []
  for marker, group in by_marker.items():
    for subset, keep in SUBSETS.items():
      found = [r[6] for r in group if keep(r[7])]
      counts = count_outcomes(found)
      if not sum(counts.values()) and subset != "all":
        continue
      rate = marker_rates(counts)
      out.append([name, marker, subset, sum(counts.values()),
                  counts["TP"], counts["FP"], counts["FN"],
                  rate["correct_share"], rate["precision"]])
  return out


def main(argv):
  if len(argv) != 3:
    sys.exit(__doc__)
  settings_path, work, results = argv
  with open(settings_path) as handle:
    reported = yaml.safe_load(handle)["reported_verdicts"]
  by_sample = defaultdict(list)
  for t in runs.read_table(os.path.join(work, "expected_markers.tsv")):
    by_sample[t["sample"]].append(t)
  calls, summary = [], []
  for name in runs.set_names(work):
    rows = []
    for sample, truth in by_sample.items():
      found = runs.load(work, name, sample)
      if found is not None:
        rows += call_rows(name, truth, found, reported)
    calls += rows
    summary += summary_rows(name, rows)
  runs.write_table(os.path.join(results, "marker_calls.tsv"), CALL_HEADER,
                   calls)
  runs.write_table(os.path.join(results, "marker_summary.tsv"),
                   SUMMARY_HEADER, summary)


if __name__ == "__main__":
  main(sys.argv[1:])
