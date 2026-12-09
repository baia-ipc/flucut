#!/usr/bin/env python3
# (c) 2026 Giorgio Gonnella
"""The outcomes of allele_weight.py counted.

  allele_weight_summary.py --dir <dir>

Reads allele_weight_positions.tsv of <dir> and writes allele_weight_summary.tsv:
for each group, kind of error (error_types.py) and what the raw consensus has
(class_name: base, ambiguity code, N), the positions tested, the median share
of deletion reads among the reads covering them (and, in the rows `unchanged`,
among the control positions), and the positions of each outcome. Also
writes the calls of IRMA's rule from all the reads that differ from the
call of the raw consensus (`rule_agrees`): the share of positions where the
rule gives the call of the raw consensus, from the tested positions.
"""

import argparse
import csv
import os
import statistics
from collections import Counter, defaultdict

from arm_tables import write

OUTCOMES = ["other reads give the cut call", "near a threshold",
            "other reads give the raw call", "other reads give another call"]
COLUMNS = ["group", "error", "class_name", "positions", "median_share_deletion",
           "rule_agrees"] + OUTCOMES


def summary(rows):
  groups = defaultdict(list)
  for r in rows:
    groups[(r["group"], r["error"], r["class_name"])].append(r)
  out = []
  for key, rs in sorted(groups.items()):
    shares = [float(r["share_deletion"]) for r in rs
              if r["share_deletion"] != ""]
    c = Counter(r["outcome"] for r in rs)
    agree = [r["call_all"] == r["before"] for r in rs if r["before"] != ""]
    out.append(dict(zip(["group", "error", "class_name"], key)) | {
        "positions": len(rs),
        "median_share_deletion": round(statistics.median(shares), 3)
        if shares else "",
        "rule_agrees": round(sum(agree) / len(agree), 3) if agree else ""}
        | {o: c[o] for o in OUTCOMES})
  return out


def main():
  ap = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
  ap.add_argument("--dir", required=True)
  args = ap.parse_args()
  with open(os.path.join(args.dir, "allele_weight_positions.tsv"),
            newline="") as handle:
    rows = list(csv.DictReader(handle, delimiter="\t"))
  write(os.path.join(args.dir, "allele_weight_summary.tsv"), summary(rows),
        COLUMNS)


if __name__ == "__main__":
  main()
