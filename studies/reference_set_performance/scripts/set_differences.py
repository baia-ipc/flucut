#!/usr/bin/env python3
"""
The markers the two sets call differently, with the truth.

Usage:
    set_differences.py <results-dir>

Reads marker_calls.tsv (marker_tables.py) and writes
marker_differences.tsv: one row per sample and marker where the first set
and another set give a different reported value (or one reports and the
other does not), with both values, the truth, and who is right (`right`:
the sets whose outcome is TP; none if both are wrong or silent; no truth
where the truth has no value).
"""

import os
import sys
from collections import defaultdict

import runs

HEADER = ["sample", "marker", "expected", "frameshift", "first_set",
          "first_value", "first_outcome", "other_set", "other_value",
          "other_outcome", "right"]


def who_is_right(first, other):
  if first["outcome"] == "no truth":
    return "no truth"
  right = [r["set"] for r in (first, other) if r["outcome"] == "TP"]
  return " and ".join(right) if right else "neither"


def differences(rows, first_set):
  """The rows of marker_differences.tsv from marker_calls rows."""
  by_key = defaultdict(dict)
  for r in rows:
    by_key[(r["sample"], r["marker"])][r["set"]] = r
  out = []
  for (sample, marker), sets in sorted(by_key.items()):
    first = sets.get(first_set)
    if first is None:
      continue
    for name, other in sets.items():
      if name == first_set or first["reported"] == other["reported"]:
        continue
      out.append([sample, marker, first["expected"], first["frameshift"],
                  first_set, first["reported"], first["outcome"], name,
                  other["reported"], other["outcome"],
                  who_is_right(first, other)])
  return out


def main(argv):
  if len(argv) != 1:
    sys.exit(__doc__)
  results = argv[0]
  rows = runs.read_table(os.path.join(results, "marker_calls.tsv"))
  if not rows:
    return
  first_set = rows[0]["set"]
  runs.write_table(os.path.join(results, "marker_differences.tsv"), HEADER,
                   differences(rows, first_set))


if __name__ == "__main__":
  main(sys.argv[1:])
