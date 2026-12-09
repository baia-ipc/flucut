#!/usr/bin/env python3
# (c) 2026 Giorgio Gonnella
"""Junctions at the changed positions of a dataset without a classifier
folder (the Illumina runs), from the reads that split there.

  split_read_junctions.py --samples <irma_runs.tsv> --positions
      <error_positions.tsv> --out <junctions.tsv>

At each changed position, the reads of the BAM of the IRMA run of the raw
reads that end within NEAR bases of it with a soft-clipped tail of at least
MIN_TAIL bases are taken (at most MAX_TAILS of them); each tail is aligned
(edlib, both strands, at most 10% edits) to the consensus of the segment. A
tail that maps at least MIN_GAP bases from the end of its read is a split
read. The tails are grouped by the position they map to (positions within
GROUP bases are one); a group of at least MIN_READS tails gives a junction
(from = the end of the reads at the position, to = where the tails map,
reads = the tails of the group). Writes a row for each junction: sample,
segment, from, to, reads, tails tested.
"""

import argparse
import csv
import os
import random
import sys
from collections import Counter

import edlib
import pysam

NEAR, MIN_TAIL, MIN_GAP, MAX_TAILS = 20, 30, 80, 300
GROUP, MIN_READS = 10, 20
COLUMNS = ["sample_id", "segment", "from", "to", "reads", "tails_tested"]


def reverse_complement(s):
  return s[::-1].translate(str.maketrans("ACGTacgt", "TGCAtgca"))


def tails_near(bam, name, position):
  """(read end, tail sequence) of the reads that end near <position> with a
  soft-clipped tail."""
  out = []
  for a in bam.fetch(name, max(0, position - NEAR - 5), position + NEAR + 5):
    q, ct = a.query_sequence, a.cigartuples
    if ct[-1][0] == 4 and ct[-1][1] >= MIN_TAIL and \
        abs(a.reference_end - position) <= NEAR:
      out.append((a.reference_end, q[-ct[-1][1]:]))
    if ct[0][0] == 4 and ct[0][1] >= MIN_TAIL and \
        abs(a.reference_start - position) <= NEAR:
      out.append((a.reference_start, q[:ct[0][1]]))
  return out


def maps_to(tail, consensus):
  """The (start, end) where the tail maps in the consensus, or None."""
  best = None
  for s in (tail, reverse_complement(tail)):
    r = edlib.align(s, consensus, mode="HW", task="locations")
    d = r["editDistance"]
    if 0 <= d <= 0.1 * len(s) and (best is None or d < best[0]):
      best = (d, r["locations"][0])
  return best[1] if best else None


def junctions_at(tails, consensus):
  """[(from, to, reads)] of the tails that map far from their read end."""
  found = []
  for edge, tail in tails:
    where = maps_to(tail, consensus)
    if where and min(abs(where[0] - edge), abs(where[1] - edge)) >= MIN_GAP:
      found.append((edge, where[0]))
  groups = Counter((e // GROUP * GROUP, w // GROUP * GROUP) for e, w in found)
  return [(e, w, n) for (e, w), n in groups.items() if n >= MIN_READS]


def main():
  ap = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
  ap.add_argument("--samples", required=True)
  ap.add_argument("--positions", required=True)
  ap.add_argument("--out", required=True)
  args = ap.parse_args()
  here = os.path.dirname(os.path.abspath(__file__))
  sys.path[:0] = [os.path.join(here, "..", "..", "..", "eval-tools",
                               "sample-runner")]
  from sample_runner import consensus_pairs as cp
  with open(args.samples, newline="") as handle:
    runs = {r[0]: r for r in csv.reader(handle, delimiter="\t") if r}
  with open(args.positions, newline="") as handle:
    rows = list(csv.DictReader(handle, delimiter="\t"))
  rng, out, seen = random.Random(1), [], set()
  for r in rows:
    if r["position"] == "":
      continue
    irma = cp.IrmaRun(runs[r["sample_id"]][1])
    seg, pos = int(r["segment"]), int(r["position"])
    bam = pysam.AlignmentFile(irma.bam(seg))
    tails = tails_near(bam, irma.segment_name(seg), pos)
    rng.shuffle(tails)
    tails = tails[:MAX_TAILS]
    for a, b, n in junctions_at(tails, irma.plain(seg)):
      if (r["sample_id"], seg, a, b) not in seen:
        seen.add((r["sample_id"], seg, a, b))
        out.append({"sample_id": r["sample_id"], "segment": seg, "from": a,
                    "to": b, "reads": n, "tails_tested": len(tails)})
  with open(args.out, "w", newline="") as handle:
    w = csv.DictWriter(handle, COLUMNS, delimiter="\t")
    w.writeheader()
    w.writerows(out)
  print(f"{len(out)} junctions", file=sys.stderr)


if __name__ == "__main__":
  main()
