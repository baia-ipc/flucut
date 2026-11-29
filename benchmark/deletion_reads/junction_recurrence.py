#!/usr/bin/env python3
# (c) 2026 Giorgio Gonnella
"""Recurrence across runs of the junctions found by flucut, by deletion
length.

A junction of a sample recurs if a sample of another run has a junction
on the same reference record whose two ends are both within --tolerance
bases (the samples placed on another record of the same segment are not
compared). Null: per reference record, the left and right ends of all
junctions are paired at random, each sample keeping its number of
junctions (--draws draws, seeded), and counted the same way.

Input: <out>.junctions.tsv of junction_census.py (junctions with at
least its --min-carriers reads); only the junctions carried by fewer than
--max-share of their spanning reads are used.

Output (TSV, stdout): gap class, junctions, share recurring in another
run, the same in the null.

Usage:
  junction_recurrence.py <junctions.tsv> [--max-share X] [--tolerance N]
      [--draws N] [--seed N]
"""

import argparse
import bisect
import csv
import random
from collections import defaultdict

CLASSES = [(15, 30), (30, 50), (50, 80), (80, 100), (100, 250),
           (250, 10**9)]


def class_of(gap):
  for lo, hi in CLASSES:
    if lo <= gap < hi:
      return f"{lo}-{hi - 1}" if hi < 10**9 else f">={lo}"
  return None


def recurring(junctions, tolerance):
  """For each (run, left, right) of <junctions> (one reference record),
  whether a junction of another run has both ends within <tolerance>."""
  order = sorted(range(len(junctions)), key=lambda i: junctions[i][1])
  lefts = [junctions[i][1] for i in order]
  out = [False] * len(junctions)
  for i, (run, lt, rf) in enumerate(junctions):
    k = bisect.bisect_left(lefts, lt - tolerance)
    while k < len(order) and lefts[k] <= lt + tolerance:
      run2, _, rf2 = junctions[order[k]]
      if run2 != run and abs(rf2 - rf) <= tolerance:
        out[i] = True
        break
      k += 1
  return out


def main():
  p = argparse.ArgumentParser()
  p.add_argument("junctions")
  p.add_argument("--max-share", type=float, default=0.2)
  p.add_argument("--tolerance", type=int, default=2)
  p.add_argument("--draws", type=int, default=10)
  p.add_argument("--seed", type=int, default=1)
  a = p.parse_args()
  rng = random.Random(a.seed)
  by_ref = defaultdict(list)
  with open(a.junctions) as f:
    for r in csv.DictReader(f, delimiter="\t"):
      if float(r["share"]) < a.max_share:
        by_ref[r["reference"]].append((r["sample"].split("/")[0],
                                       int(r["left_to"]),
                                       int(r["right_from"])))
  observed, null = defaultdict(list), defaultdict(list)
  for ref, items in sorted(by_ref.items()):
    for (run, lt, rf), rec in zip(items, recurring(items, a.tolerance)):
      c = class_of(rf - lt)
      if c is not None:
        observed[c].append(rec)
    for _ in range(a.draws):
      rights = [rf for _, _, rf in items]
      rng.shuffle(rights)
      drawn = [(run, lt, rf) for (run, lt, _), rf in zip(items, rights)
               if rf - lt >= 15]
      for (run, lt, rf), rec in zip(drawn, recurring(drawn, a.tolerance)):
        c = class_of(rf - lt)
        if c is not None:
          null[c].append(rec)
  print("gap\tjunctions\tshare_recurring_other_run\tnull")
  for lo, hi in CLASSES:
    c = f"{lo}-{hi - 1}" if hi < 10**9 else f">={lo}"
    obs, nul = observed.get(c, []), null.get(c, [])
    print(f"{c}\t{len(obs)}\t" +
          (f"{sum(obs) / len(obs):.4f}" if obs else "NA") + "\t" +
          (f"{sum(nul) / len(nul):.4f}" if nul else "NA"))


if __name__ == "__main__":
  main()
