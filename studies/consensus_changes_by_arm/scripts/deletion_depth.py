#!/usr/bin/env python3
# (c) 2026 Giorgio Gonnella
"""The depth by read origin that flucut reports in the run that only cuts
the deletion reads (the arm), for each sample.

  deletion_depth.py --samples <samples.tsv> --arm <arm> --out <file>

<samples.tsv>: sample and flucut_dir, as for priming_sites.py. Writes a
row for each sample and segment: the mean depth of the reference flucut
chose, and the share of it that comes from reads with an internal deletion.
It comes from the summary flucut writes (flucut_summary.json); nothing is
mapped or computed again.
"""

import argparse
import json
import os
import sys

from priming_sites import arm_flucut_dir, depth_of, read_samples, write

DELETION = ("deletion",)    # the start of the cover class of those reads


def main():
  ap = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
  ap.add_argument("--samples", required=True)
  ap.add_argument("--arm", required=True)
  ap.add_argument("--out", required=True)
  args = ap.parse_args()
  rows, missing = [], 0
  for sample, flucut_dir in read_samples(args.samples):
    path = os.path.join(arm_flucut_dir(flucut_dir, args.arm),
                        "flucut_summary.json")
    if not os.path.exists(path):
      missing += 1
      continue
    with open(path) as handle:
      summary = json.load(handle)
    for r in depth_of(sample, summary, DELETION):
      r["deletion_share"] = r.pop("internal_share")
      rows.append(r)
  write(args.out, rows, ["sample_id", "gene", "reference", "mean_depth",
                         "deletion_share"])
  print(f"{len(rows)} segments, {missing} samples without the summary",
        file=sys.stderr)


if __name__ == "__main__":
  main()
