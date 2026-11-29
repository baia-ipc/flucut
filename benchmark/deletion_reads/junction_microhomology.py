#!/usr/bin/env python3
# (c) 2026 Giorgio Gonnella
"""Microhomology at the junctions found by flucut, by deletion length.

The microhomology of a junction is the number of bases by which the
deletion can be moved, left or right, without changing the read: the
stretch the two flanks share (as in the study of junction features). It
is measured on the reference record flucut placed the reads on, not on
the sample's own sequence. Null: the left breakpoint of a junction paired
with the right breakpoint of another junction of the same sample and
reference, at least --min-gap bases further on (--draws draws per
junction, seeded).

Input: <out>.junctions.tsv of junction_census.py. Only the junctions
carried by fewer than --max-share of their spanning reads are used (the
sample's own differences from its reference are left out).

Output (TSV, stdout): gap class, junctions, then for each threshold of
--at-least the share of the junctions and of the null with at least that
many bases of microhomology.

Usage:
  junction_microhomology.py <junctions.tsv> <references>... [--max-share X]
      [--min-gap N] [--draws N] [--seed N] [--at-least LIST]
"""

import argparse
import csv
import random
from collections import defaultdict

CLASSES = [(15, 30), (30, 50), (50, 80), (80, 100), (100, 250),
           (250, 10**9)]


def read_fasta(paths):
  seqs, name = {}, None
  for path in paths:
    with open(path) as f:
      for line in f:
        line = line.strip()
        if line.startswith(">"):
          name = line[1:].split()[0]
          seqs.setdefault(name, [])
        elif name is not None:
          seqs[name].append(line.upper())
  return {k: "".join(v) for k, v in seqs.items()}


def microhomology(seq, left_to, right_from):
  """Bases by which the deletion [left_to, right_from) can be moved."""
  k = 0
  while right_from + k < len(seq) and seq[left_to + k] == seq[right_from + k]:
    k += 1
  j = 0
  while (left_to - 1 - j >= 0 and
         seq[left_to - 1 - j] == seq[right_from - 1 - j]):
    j += 1
  return k + j


def class_of(gap):
  for lo, hi in CLASSES:
    if lo <= gap < hi:
      return f"{lo}-{hi - 1}" if hi < 10**9 else f">={lo}"
  return None


def main():
  p = argparse.ArgumentParser()
  p.add_argument("junctions")
  p.add_argument("references", nargs="+")
  p.add_argument("--max-share", type=float, default=0.2)
  p.add_argument("--min-gap", type=int, default=15)
  p.add_argument("--draws", type=int, default=10)
  p.add_argument("--seed", type=int, default=1)
  p.add_argument("--at-least", default="2,3,5")
  a = p.parse_args()
  thresholds = [int(x) for x in a.at_least.split(",")]
  seqs = read_fasta(a.references)
  rng = random.Random(a.seed)
  groups = defaultdict(list)
  with open(a.junctions) as f:
    for r in csv.DictReader(f, delimiter="\t"):
      if float(r["share"]) < a.max_share and r["reference"] in seqs:
        groups[r["sample"], r["reference"]].append(
            (int(r["left_to"]), int(r["right_from"])))
  observed, null = defaultdict(list), defaultdict(list)
  for (sample, ref), items in sorted(groups.items()):
    seq = seqs[ref]
    rights = [rf for _, rf in items]
    for lt, rf in items:
      c = class_of(rf - lt)
      if c is None:
        continue
      observed[c].append(microhomology(seq, lt, rf))
      gap = rf - lt
      candidates = [x for x in rights
                    if x - lt >= a.min_gap and x != rf and
                    class_of(x - lt) == c]
      for _ in range(a.draws if candidates else 0):
        null[c].append(microhomology(seq, lt, rng.choice(candidates)))
  print("gap\tjunctions\tnull_pairs\t" + "\t".join(
      f"share_ge_{t}\tnull_ge_{t}" for t in thresholds))
  for lo, hi in CLASSES:
    c = f"{lo}-{hi - 1}" if hi < 10**9 else f">={lo}"
    obs, nul = observed.get(c, []), null.get(c, [])
    cells = []
    for t in thresholds:
      cells.append(f"{sum(x >= t for x in obs) / len(obs):.4f}" if obs
                   else "NA")
      cells.append(f"{sum(x >= t for x in nul) / len(nul):.4f}" if nul
                   else "NA")
    print(f"{c}\t{len(obs)}\t{len(nul)}\t" + "\t".join(cells))


if __name__ == "__main__":
  main()
