#!/usr/bin/env python3
"""
The subtype and the chosen references of each run against the truth.

Usage:
    subtype_tables.py <settings.yaml> <work-dir> <results-dir>

Reads work/expected_subtype.tsv (make_truth.py) and the summaries of
work/flucut/<set>/<sample>/. Writes

- subtype_calls.tsv: per sample and set, the HA and the NA subtype
  expected and called, each correct, wrong or not located (flucut names
  none);
- reference_calls.tsv: per sample, set and segment, the reference flucut
  chose, whether it is a record of that segment, and for the HA and the NA
  whether its subtype is the expected one (right, wrong, unknown where the
  record names none);
- subtype_summary.tsv: per set, the counts of both.
"""

import os
import sys
from collections import Counter

import runs
from score import subtype_outcome

GENES = {"HA": "ha", "NA": "na"}
CALL_HEADER = ["sample", "set", "ha_expected", "ha_called", "ha_outcome",
               "na_expected", "na_called", "na_outcome"]
REF_HEADER = ["sample", "set", "segment", "gene", "reference",
              "reference_segment", "segment_right", "subtype_expected",
              "reference_subtype", "subtype_right"]
SUMMARY_HEADER = ["set", "samples", "subtypes", "correct", "wrong",
                  "not_located", "ha_correct", "ha_wrong", "ha_not_located",
                  "na_correct", "na_wrong", "na_not_located",
                  "segments_with_reference", "segment_right",
                  "segment_wrong", "ha_na_references", "subtype_right",
                  "subtype_wrong", "subtype_unknown"]


def subtype_rows(sample, name, expected, summary):
  row = [sample, name]
  for gene, key in GENES.items():
    want, called = expected[key], summary[key] or ""
    row += [want, called, subtype_outcome(want, called)]
  return row


def reference_rows(sample, name, expected, summary):
  rows = []
  for seg in summary["segments"]:
    gene = seg["gene"]
    right = ("" if not seg["reference"] else
             "right" if str(seg["reference_segment"]) == str(seg["number"])
             else "wrong")
    want = expected.get(GENES.get(gene, ""), "")
    got = seg["reference_" + GENES[gene]] if gene in GENES else ""
    sub = ""
    if gene in GENES and seg["reference"] and want:
      sub = ("unknown" if not got else "right" if got == want else "wrong")
    rows.append([sample, name, seg["number"], gene, seg["reference"],
                 seg["reference_segment"], right, want, got, sub])
  return rows


def summarise(name, calls, refs):
  """One row of subtype_summary.tsv from the call and reference rows of a
  set."""
  c = Counter()
  samples = {r[0] for r in calls}
  for r in calls:
    for pos, gene in ((4, "ha"), (7, "na")):
      if r[pos] != "no truth":
        c[r[pos]] += 1
        c[gene + "_" + r[pos]] += 1
  rights = Counter(r[6] for r in refs if r[6])
  subs = Counter(r[9] for r in refs if r[9])
  return [name, len(samples), c["correct"] + c["wrong"] + c["not located"],
          c["correct"], c["wrong"], c["not located"],
          c["ha_correct"], c["ha_wrong"], c["ha_not located"],
          c["na_correct"], c["na_wrong"], c["na_not located"],
          rights["right"] + rights["wrong"], rights["right"],
          rights["wrong"], sum(subs.values()), subs["right"],
          subs["wrong"], subs["unknown"]]


def main(argv):
  if len(argv) != 3:
    sys.exit(__doc__)
  _, work, results = argv
  truth = {r["sample"]: r for r in runs.read_table(
      os.path.join(work, "expected_subtype.tsv"))}
  summary_rows = []
  all_calls, all_refs = [], []
  for name in runs.set_names(work):
    calls, refs = [], []
    for sample, expected in truth.items():
      summary = runs.load(work, name, sample)
      if summary is None:
        continue
      calls.append(subtype_rows(sample, name, expected, summary))
      refs += reference_rows(sample, name, expected, summary)
    summary_rows.append(summarise(name, calls, refs))
    all_calls += calls
    all_refs += refs
  runs.write_table(os.path.join(results, "subtype_calls.tsv"), CALL_HEADER,
                   all_calls)
  runs.write_table(os.path.join(results, "reference_calls.tsv"), REF_HEADER,
                   all_refs)
  runs.write_table(os.path.join(results, "subtype_summary.tsv"),
                   SUMMARY_HEADER, summary_rows)


if __name__ == "__main__":
  main(sys.argv[1:])
