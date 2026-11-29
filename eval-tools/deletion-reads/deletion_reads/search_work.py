#!/usr/bin/env python3
# (c) 2026 Giorgio Gonnella
"""How many reads a rule sends to the junction search, and how much
alignment that costs, counted rather than timed (the count does not
depend on the load of the machine).

For each sample directory (run-diagnostics.sh or classify-reads.sh: a
junctions.tsv.gz with one row per read searched at the floor of the
diagnostics, and flucut's summary), and for each search floor given:

  reads_in     the reads of the sample (flucut's summary)
  searched     the reads whose template is short of the distance between
               its ends by at least the floor ("present": by more than
               max(100, distance / 10), flucut's allowance before the
               change)
  cells        the cells of the banded alignments of their junction
               search (locate_by_alignment() in src/seq/reads/junction.c:
               two alignments of the n bases left between the probes,
               each 2 * (8 + n / 8) + 1 cells wide); the probes, a few
               per read, are not counted

Output (TSV, stdout): sample, floor, reads_in, searched, cells.

Usage: deletion-reads search-work <floors> <sample dir>...
<floors>: comma-separated, e.g. present,60,20
"""

import csv
import gzip
import os
import sys


def reads_in(directory):
  for name in ("summary.tsv", "flucut_summary.tsv"):
    path = os.path.join(directory, name)
    if os.path.exists(path):
      with open(path) as f:
        rows = list(csv.DictReader(f, delimiter="\t"))
      return sum(int(r["reads_in"]) for r in rows)
  return 0


def main():
  floors = sys.argv[1].split(",")
  print("sample\tfloor\treads_in\tsearched\tcells")
  for directory in sys.argv[2:]:
    searched = {f: 0 for f in floors}
    cells = {f: 0 for f in floors}
    with gzip.open(os.path.join(directory, "junctions.tsv.gz"), "rt") as f:
      for r in csv.DictReader(f, delimiter="\t"):
        distance = int(r["distance"])
        short = distance - int(r["template_len"])
        n = max(int(r["aligned"]), 0)
        work = 2 * n * (2 * (8 + n // 8) + 1)
        for floor in floors:
          if (short > max(100, distance // 10) if floor == "present"
              else short >= int(floor)):
            searched[floor] += 1
            cells[floor] += work
    total = reads_in(directory)
    name = directory.rstrip("/")
    for floor in floors:
      print(f"{name}\t{floor}\t{total}\t{searched[floor]}\t{cells[floor]}")


if __name__ == "__main__":
  main()
