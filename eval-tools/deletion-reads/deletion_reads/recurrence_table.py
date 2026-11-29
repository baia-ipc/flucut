#!/usr/bin/env python3
# (c) 2026 Giorgio Gonnella
"""Recurrence across runs of the junctions found by flucut, by deletion
length.

A junction of a sample recurs if a sample of another run has a junction
on the same reference record whose two ends are both within --tolerance
bases (the samples placed on another record of the same segment are not
compared); see deletion_reads.junctions. Null: on each reference
record, each sample keeps its number of junctions, with the left and the
right end of each drawn independently from those of all the junctions of
the record (--draws draws, seeded), and counted the same way.

Input: <out>.junctions.tsv of deletion-reads census (junctions with at
least its --min-carriers reads); only the junctions carried by fewer than
--max-share of their spanning reads are used (0 or less: all).

Output (TSV, stdout): gap class, junctions, share recurring in another
run, the same in the null.

Usage:
  deletion-reads recurrence <junctions.tsv> [--max-share X] [--tolerance N]
      [--draws N] [--seed N]
"""

import argparse
import csv
from collections import defaultdict

import numpy as np

from .gap_classes import class_of, labels
from .junctions import matched_samples, random_junctions

MIN_GAP = 15


def recurring(left, right, runs, tolerance):
  """For each junction of one reference record, whether a junction of
  another run has both ends within `tolerance`."""
  found = matched_samples(left, right, runs, tolerance)
  return [len(m) > 0 for m in found]


def main():
  p = argparse.ArgumentParser()
  p.add_argument("junctions")
  p.add_argument("--max-share", type=float, default=0.2)
  p.add_argument("--tolerance", type=int, default=2)
  p.add_argument("--draws", type=int, default=10)
  p.add_argument("--seed", type=int, default=1)
  a = p.parse_args()
  rng = np.random.default_rng(a.seed)
  by_ref = defaultdict(list)
  with open(a.junctions) as f:
    for r in csv.DictReader(f, delimiter="\t"):
      if a.max_share <= 0 or float(r["share"]) < a.max_share:
        by_ref[r["reference"]].append((r["sample"].split("/")[0],
                                       int(r["left_to"]),
                                       int(r["right_from"])))
  observed, null = defaultdict(list), defaultdict(list)
  for ref, items in sorted(by_ref.items()):
    run_ids = {run: i for i, run in enumerate(sorted({x[0] for x in items}))}
    S = np.array([run_ids[x[0]] for x in items], dtype=np.int64)
    L = np.array([x[1] for x in items], dtype=np.int64)
    R = np.array([x[2] for x in items], dtype=np.int64)
    for lt, rf, rec in zip(L, R, recurring(L, R, S, a.tolerance)):
      c = class_of(rf - lt)
      if c is not None:
        observed[c].append(rec)
    for _ in range(a.draws):
      parts = []
      for s in np.unique(S):
        n = int(np.sum(S == s))
        rl, rr = random_junctions(L, R, n, MIN_GAP, rng)
        parts.append((np.full(len(rl), s), rl, rr))
      Sd = np.concatenate([x[0] for x in parts])
      Ld = np.concatenate([x[1] for x in parts])
      Rd = np.concatenate([x[2] for x in parts])
      for lt, rf, rec in zip(Ld, Rd, recurring(Ld, Rd, Sd, a.tolerance)):
        c = class_of(rf - lt)
        if c is not None:
          null[c].append(rec)
  print("gap\tjunctions\tshare_recurring_other_run\tnull")
  for c in labels():
    obs, nul = observed.get(c, []), null.get(c, [])
    print(f"{c}\t{len(obs)}\t" +
          (f"{sum(obs) / len(obs):.4f}" if obs else "NA") + "\t" +
          (f"{sum(nul) / len(nul):.4f}" if nul else "NA"))


if __name__ == "__main__":
  main()
