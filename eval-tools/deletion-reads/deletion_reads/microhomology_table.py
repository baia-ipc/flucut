#!/usr/bin/env python3
# (c) 2026 Giorgio Gonnella
"""Microhomology at the junctions found by flucut, by deletion length.

The microhomology of a junction is the number of bases by which the
deletion can be moved, left or right, without changing the read, counting
only A, C, G and T and at most the length of the deletion (see
deletion_reads.junctions). It is measured on the reference record flucut
placed the reads on, not on the sample's own sequence. Null: the left
breakpoint of a junction paired with the right breakpoint of another
junction of the same sample and reference, at least --min-gap bases
further on, in the same class of deletion length (--draws draws per
junction, seeded).

Input: <out>.junctions.tsv of deletion-reads census. Only the junctions
carried by fewer than --max-share of their spanning reads are used (the
sample's own differences from its reference are left out; 0 or less: all).

Output (TSV, stdout): gap class, junctions, then for each threshold of
--at-least the share of the junctions and of the null with at least that
many bases of microhomology.

Usage:
  deletion-reads microhomology <junctions.tsv> <references>...
      [--max-share X] [--min-gap N] [--draws N] [--seed N] [--at-least LIST]
"""

import argparse
import csv
import random
from collections import defaultdict

from Bio import SeqIO

from .gap_classes import class_of, labels
from .junctions import microhomology


def read_fasta(paths):
  seqs = {}
  for path in paths:
    for record in SeqIO.parse(path, "fasta"):
      seqs[record.id] = str(record.seq).upper()
  return seqs


def junction_microhomology(seq, left_to, right_from):
  """Microhomology of the junction whose missing bases are the 0-based
  [left_to, right_from)."""
  return microhomology(seq, left_to + 1, right_from)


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
      if (a.max_share <= 0 or float(r["share"]) < a.max_share) and \
          r["reference"] in seqs:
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
      observed[c].append(junction_microhomology(seq, lt, rf))
      candidates = [x for x in rights
                    if x - lt >= a.min_gap and x != rf and
                    class_of(x - lt) == c]
      for _ in range(a.draws if candidates else 0):
        null[c].append(junction_microhomology(seq, lt,
                                              rng.choice(candidates)))
  print("gap\tjunctions\tnull_pairs\t" + "\t".join(
      f"share_ge_{t}\tnull_ge_{t}" for t in thresholds))
  for c in labels():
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
