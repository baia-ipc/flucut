#!/usr/bin/env python3
"""Counts of the calls of each build, and the calls that change between
two builds.

Usage: compare_builds.py <calls.tsv> <results dir> [<before>:<after> ...]

<calls.tsv>: the table of score_calls.py. Writes into <results dir>:

  counts.tsv          per build, dataset, marker (and "all") and subset
                      of the samples ("all", and "no_frameshift" where
                      the tool warns of no frameshift before the
                      position): TP, FP, FN, TN, no_truth, and
                      not_firm, the values given with a verdict that is
                      not reported (they count as FN or TN)
  changes.tsv         every call whose value, verdict or class differs
                      between the two builds of a pair, with its change:
                      gained (FN to TP), lost (TP to FN or FP), new error
                      (FN or TN to FP), corrected (FP to TP), or the two
                      classes (e.g. TN to no_truth; FP to FP for another
                      wrong value; same for a change of verdict only)
  changes_summary.tsv the changes counted per pair, dataset and change
"""

import csv
import os
import sys
from collections import Counter

CLASSES = ["TP", "FP", "FN", "TN", "no_truth"]
NAMED = {("FN", "TP"): "gained", ("TP", "FN"): "lost",
         ("TP", "FP"): "lost", ("FN", "FP"): "new error",
         ("TN", "FP"): "new error",
         ("FP", "TP"): "corrected"}


def read_table(path):
  with open(path, newline="") as f:
    return list(csv.DictReader(f, delimiter="\t"))


def write_rows(path, fields, rows):
  with open(path, "w", newline="") as f:
    w = csv.DictWriter(f, fields, delimiter="\t", lineterminator="\n")
    w.writeheader()
    w.writerows(rows)


def tally(rows):
  n = Counter(r["class"] for r in rows)
  out = {c: n[c] for c in CLASSES}
  out["not_firm"] = sum(r["firm"] == "no" and r["value"] != ""
                        for r in rows)
  return out


def count_rows(calls):
  groups = {}
  for r in calls:
    for marker in ("all", r["marker"]):
      subsets = ["all"] + (["no_frameshift"] if r["frameshift"] == "no"
                           else [])
      for subset in subsets:
        key = (r["build"], r["dataset"], marker, subset)
        groups.setdefault(key, []).append(r)
  out = []
  for (build, dataset, marker, subset), rows in sorted(groups.items()):
    out.append({"build": build, "dataset": dataset, "marker": marker,
                "subset": subset, "calls": len(rows), **tally(rows)})
  return out


def change_of(before, after):
  pair = (before["class"], after["class"])
  if pair in NAMED:
    return NAMED[pair]
  return "%s to %s" % pair


def change_rows(calls, before, after):
  by_key = {}
  for r in calls:
    if r["build"] in (before, after):
      key = (r["dataset"], r["sample"], r["marker"])
      by_key.setdefault(key, {})[r["build"]] = r
  out = []
  for (dataset, sample, marker), pair in sorted(by_key.items()):
    a, b = pair.get(before), pair.get(after)
    if a is None or b is None:
      continue
    if (a["value"], a["verdict"], a["class"]) == \
       (b["value"], b["verdict"], b["class"]):
      continue
    out.append({"pair": "%s:%s" % (before, after), "dataset": dataset,
                "sample": sample, "marker": marker,
                "truth_source": a["truth_source"], "truth": a["truth"],
                "value_before": a["value"], "verdict_before": a["verdict"],
                "class_before": a["class"], "value_after": b["value"],
                "verdict_after": b["verdict"], "class_after": b["class"],
                "change": change_of(a, b)})
  return out


def main(argv):
  if len(argv) < 3:
    sys.exit(__doc__)
  calls = read_table(argv[1])
  results = argv[2]
  counts = count_rows(calls)
  write_rows(os.path.join(results, "counts.tsv"),
             ["build", "dataset", "marker", "subset", "calls"] + CLASSES +
             ["not_firm"], counts)
  changes = []
  for pair in argv[3:]:
    before, after = pair.split(":")
    changes += change_rows(calls, before, after)
  fields = ["pair", "dataset", "sample", "marker", "truth_source", "truth",
            "value_before", "verdict_before", "class_before", "value_after",
            "verdict_after", "class_after", "change"]
  write_rows(os.path.join(results, "changes.tsv"), fields, changes)
  summary = Counter((c["pair"], c["dataset"], c["change"]) for c in changes)
  write_rows(os.path.join(results, "changes_summary.tsv"),
             ["pair", "dataset", "change", "calls"],
             [{"pair": p, "dataset": d, "change": c, "calls": n}
              for (p, d, c), n in sorted(summary.items())])
  print("%d changed calls" % len(changes))


if __name__ == "__main__":
  main(sys.argv)
