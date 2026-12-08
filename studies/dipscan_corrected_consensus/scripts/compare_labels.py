#!/usr/bin/env python3
"""The consensus of each arm against the published deletion labels of the
samples (the resource `labels`: per sample and segment the curators' flag
and DIPScan's breakpoints on the reference genome).

Usage:
  compare_labels.py <labels.tsv>
For each sample whose `label` is in the table, each segment and arm: the
internal gaps of 150 or more bases (DIPScan's own limit) of the consensus
against the reference segment of DIPScan, as stretches of the reference,
and how many of them lie within 20 bases, at both ends, of a breakpoint
pair DIPScan published for the segment.

Writes results/tables/labels_vs_consensus.tsv: one line per sample,
segment and arm.
"""

import csv
import os
import sys

import pandas as pd

from alignment import project, runs
from fasta_io import by_gene, read_fasta
from layout import ARMS, consensus_path, samples, tables_dir

MIN_GAP = 150
TOLERANCE = 20


def deletions(reference, consensus):
  """The internal gaps of the consensus of MIN_GAP or more bases, as
  (first, last) positions of the reference."""
  if not consensus or not consensus.strip("N"):
    return None
  at, _ = project(reference, consensus)
  gaps = [i for i, c in at.items() if c == "-"]
  return [r for r in runs(gaps) if r[1] - r[0] + 1 >= MIN_GAP]


def published(text):
  """"179-1979,421-1795" -> [(179, 1979), (421, 1795)]"""
  out = []
  for item in filter(None, text.split(",")):
    a, b = item.split("-")
    out.append((int(a), int(b)))
  return out


def matches(found, known):
  """How many of the stretches found lie within TOLERANCE of a published
  one at both ends."""
  return sum(any(abs(a - x) <= TOLERANCE and abs(b - y) <= TOLERANCE
                 for x, y in known) for a, b in found)


def main():
  if len(sys.argv) != 2:
    sys.exit(__doc__)
  with open(sys.argv[1]) as f:
    labels = {(r["sample"], r["segment"]): r
              for r in csv.DictReader(f, delimiter="\t")}
  rows = []
  for s in samples():
    label = s.get("label", "")
    if not any(k[0] == label for k in labels):
      continue
    reference = by_gene(read_fasta(s["reference"]))
    for arm in ARMS:
      path = consensus_path(arm, s["sample"])
      cons = by_gene(read_fasta(path)) if os.path.exists(path) else {}
      for gene, ref in reference.items():
        lab = labels[(label, gene)]
        known = published(lab["dipscan_deletions"])
        found = deletions(ref, cons.get(gene))
        rows.append({
            "sample": s["sample"], "label": label, "segment": gene,
            "arm": arm, "curators_flag": lab["manual_defective"],
            "dipscan_breakpoints": len(known),
            "dipscan_delvg_share": lab["dipscan_delvg_share"],
            "assembled": found is not None,
            "deletions_in_consensus": len(found or []),
            "stretches": ",".join(f"{a}-{b}" for a, b in found or []),
            "matching_published": matches(found or [], known)})
  os.makedirs(tables_dir(), exist_ok=True)
  pd.DataFrame(rows).to_csv(f"{tables_dir()}/labels_vs_consensus.tsv",
                            sep="\t", index=False)
  print(f"{len(rows)} lines")


if __name__ == "__main__":
  main()
