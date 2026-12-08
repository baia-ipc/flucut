#!/usr/bin/env python3
"""How many reads each build searched for each marker: the work of the
anchor search, from flucut's summaries.

Usage: anchor_searches.py <output dir> <build> ...

Reads every flucut_summary.json under <output dir>/runs/<build>/ and
<output dir>/genome/<build>/ and writes to standard output, per build,
dataset and marker: the samples, the reads searched for the marker
(reads_searched, summed) and the samples in which it was searched in at
least one read.
"""

import csv
import glob
import json
import os
import sys


def summaries(out_dir, build):
  """(dataset, path) of every summary of one build"""
  for kind in ("runs", "genome"):
    base = os.path.join(out_dir, kind, build)
    for path in glob.glob(os.path.join(base, "*", "work", "**",
                                       "flucut_summary.json"),
                          recursive=True):
      dataset = os.path.relpath(path, base).split(os.sep)[0]
      yield dataset, path


def main(argv):
  if len(argv) < 3:
    sys.exit(__doc__)
  out_dir, builds = argv[1], argv[2:]
  w = csv.writer(sys.stdout, delimiter="\t", lineterminator="\n")
  w.writerow(["build", "dataset", "marker", "samples", "reads_searched",
              "samples_searched"])
  for build in builds:
    totals = {}
    for dataset, path in summaries(out_dir, build):
      with open(path) as f:
        groups = json.load(f).get("groups") or []
      if not groups:
        continue
      for m in groups[0].get("markers") or []:
        t = totals.setdefault((dataset, m["name"]), [0, 0, 0])
        t[0] += 1
        t[1] += m.get("reads_searched", 0)
        t[2] += m.get("reads_searched", 0) > 0
    for (dataset, marker), (n, searched, with_any) in sorted(totals.items()):
      w.writerow([build, dataset, marker, n, searched, with_any])


if __name__ == "__main__":
  main(sys.argv)
