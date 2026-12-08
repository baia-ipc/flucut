#!/usr/bin/env python3
"""
The tables of the datasets pooled by group of datasets.

Usage:
    combine.py <groups.yaml> <study-results-dir> <out-dir>

<study-results-dir> holds one folder per dataset (the output of run.sh,
with results/). groups.yaml names the groups of datasets (one kind of
truth each). A dataset not run yet is left out and named on standard
error. Writes, in <out-dir>:

- subtype_by_group.tsv: per group and set, the subtypes correct, wrong
  and not located (HA and NA counted apart), and the chosen references
  that are a record of the right segment and (HA, NA) of the right subtype;
- marker_by_group.tsv: per group, set, marker (`all`: pooled over the
  markers) and subset, the counts TP, FP, FN;
- marker_differences_by_group.tsv: per group and marker, the pairs of
  values the two sets report where they differ, with how many are right
  for each set;
- marker_differences.tsv: the samples behind it.
"""

import os
import sys
from collections import Counter

import yaml

import marker_tables
import runs
import subtype_tables

DIFF_HEADER = ["group", "marker", "first_value", "other_value", "samples",
               "first_set_right", "other_set_right", "neither_right",
               "no_truth"]


def dataset_rows(root, dataset, table):
  path = os.path.join(root, dataset, "results", table)
  return runs.read_table(path) if os.path.exists(path) else None


def as_lists(rows, header):
  return [[r[h] for h in header] for r in rows]


def by_set(rows, key="set"):
  out = {}
  for r in rows:
    out.setdefault(r[key], []).append(r)
  return out


def group_rows(root, group, table):
  """The rows of `table` of every dataset of the group that has it."""
  rows, found = [], []
  for dataset in group["datasets"]:
    got = dataset_rows(root, dataset, table)
    if got is None:
      print(f"not run: {dataset} ({table})", file=sys.stderr)
      continue
    found.append(dataset)
    rows += [dict(r, dataset=dataset) for r in got]
  return rows


def subtype_rows(name, calls, refs):
  out = []
  for set_name, rows in by_set(calls).items():
    ref_rows = [r for r in refs if r["set"] == set_name]
    one = subtype_tables.summarise(
        set_name, as_lists(rows, subtype_tables.CALL_HEADER),
        as_lists(ref_rows, subtype_tables.REF_HEADER))
    out.append([name, *one])
  return out


def marker_rows(name, calls):
  out = []
  for set_name, rows in by_set(calls).items():
    out += [[name, *r] for r in marker_tables.summary_rows(
        set_name, as_lists(rows, marker_tables.CALL_HEADER))]
  return out


def difference_rows(name, rows):
  count = {}
  for r in rows:
    key = (r["marker"], r["first_value"], r["other_value"])
    c = count.setdefault(key, Counter())
    c["samples"] += 1
    right = r["right"]
    c["first" if right == r["first_set"] else "other"
      if right == r["other_set"] else
      "neither" if right == "neither" else "no_truth"] += 1
  return [[name, m, a, b, c["samples"], c["first"], c["other"],
           c["neither"], c["no_truth"]]
          for (m, a, b), c in sorted(count.items())]


def main(argv):
  if len(argv) != 3:
    sys.exit(__doc__)
  groups_path, root, out = argv
  with open(groups_path) as handle:
    groups = yaml.safe_load(handle)["groups"]
  os.makedirs(out, exist_ok=True)
  subtypes, markers, diffs, behind = [], [], [], []
  for g in groups:
    calls = group_rows(root, g, "subtype_calls.tsv")
    refs = group_rows(root, g, "reference_calls.tsv")
    mcalls = group_rows(root, g, "marker_calls.tsv")
    mdiff = group_rows(root, g, "marker_differences.tsv")
    subtypes += subtype_rows(g["name"], calls, refs)
    markers += marker_rows(g["name"], mcalls)
    diffs += difference_rows(g["name"], mdiff)
    behind += [[g["name"], r["dataset"], r["sample"], r["marker"],
                r["expected"], r["frameshift"], r["first_value"],
                r["other_value"], r["right"]] for r in mdiff]
  runs.write_table(os.path.join(out, "subtype_by_group.tsv"),
                   ["group", *subtype_tables.SUMMARY_HEADER], subtypes)
  runs.write_table(os.path.join(out, "marker_by_group.tsv"),
                   ["group", *marker_tables.SUMMARY_HEADER], markers)
  runs.write_table(os.path.join(out, "marker_differences_by_group.tsv"),
                   DIFF_HEADER, diffs)
  runs.write_table(os.path.join(out, "marker_differences.tsv"),
                   ["group", "dataset", "sample", "marker", "expected",
                    "frameshift", "first_value", "other_value", "right"],
                   behind)


if __name__ == "__main__":
  main(sys.argv[1:])
