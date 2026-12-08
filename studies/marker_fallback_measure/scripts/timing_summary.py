#!/usr/bin/env python3
"""The wall times of time_builds.sh, per input and build.

Usage: timing_summary.py <timings.tsv> <reference build>

Writes to standard output, per input and build: runs, the median,
smallest and largest wall time (seconds), the ratio of its median to
that of the reference build, and the range of the load average at the
start of its runs; then a row "all" per build with the ratio of the sums
of the medians.
"""

import csv
import statistics
import sys


def main(argv):
  if len(argv) != 3:
    sys.exit(__doc__)
  reference = argv[2]
  with open(argv[1], newline="") as f:
    rows = list(csv.DictReader(f, delimiter="\t"))
  groups = {}
  for r in rows:
    groups.setdefault((r["input"], r["build"]), []).append(r)
  medians = {k: statistics.median(float(r["seconds"]) for r in v)
             for k, v in groups.items()}
  w = csv.writer(sys.stdout, delimiter="\t", lineterminator="\n")
  w.writerow(["input", "build", "runs", "median_s", "min_s", "max_s",
              "ratio_to_" + reference, "load_min", "load_max", "hosts"])
  inputs = sorted({k[0] for k in groups})
  builds = sorted({k[1] for k in groups})
  for (inp, build), v in sorted(groups.items()):
    seconds = [float(r["seconds"]) for r in v]
    loads = [float(r["load"]) for r in v]
    ref = medians.get((inp, reference))
    w.writerow([inp, build, len(v), "%.2f" % medians[(inp, build)],
                "%.2f" % min(seconds), "%.2f" % max(seconds),
                "%.3f" % (medians[(inp, build)] / ref) if ref else "-",
                "%.1f" % min(loads), "%.1f" % max(loads),
                ",".join(sorted({r["host"] for r in v}))])
  total_ref = sum(medians.get((i, reference), 0) for i in inputs)
  for build in builds:
    total = sum(medians.get((i, build), 0) for i in inputs)
    w.writerow(["all", build, "", "%.2f" % total, "", "",
                "%.3f" % (total / total_ref) if total_ref else "-",
                "", "", ""])


if __name__ == "__main__":
  main(sys.argv)
