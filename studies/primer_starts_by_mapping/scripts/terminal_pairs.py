"""At each segment end, the reads that start at the terminus with a primer
of the segment's own pair and with a primer of another pair (from
primer_starts.tsv), and the share of the other pairs.

A read that starts at a segment terminus with the primer of a pair
designed for other segments carries that primer's bases where the
segment has its own: they are not the sequence of the segment, and
flucut removes the whole primer there (the manual, The primers).

Usage: python terminal_pairs.py <tables dir>
Output: <tables dir>/terminal_pairs.tsv
"""
import collections
import csv
import os
import sys


def main(tables):
  counts = collections.defaultdict(lambda: [0, 0])
  for r in csv.DictReader(open(os.path.join(tables, "primer_starts.tsv")),
              delimiter="\t"):
    if r["class"] != "terminal":
      continue
    counts[(r["run"], r["gene"], r["end"])][r["own_primer"] == "no"] += \
      int(r["reads"])
  out = csv.writer(open(os.path.join(tables, "terminal_pairs.tsv"), "w"),
          delimiter="\t", lineterminator="\n")
  out.writerow(["run", "gene", "end", "reads", "own_pair", "other_pair",
         "other_pair_share"])
  for key in sorted(counts):
    own, other = counts[key]
    out.writerow(list(key) + [own + other, own, other,
                 "%.3f" % (other / (own + other))])


if __name__ == "__main__":
  if len(sys.argv) != 2:
    sys.exit(__doc__)
  main(sys.argv[1])
