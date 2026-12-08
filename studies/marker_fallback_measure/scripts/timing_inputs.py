#!/usr/bin/env python3
"""The inputs of the timing: the read files and flucut options of the
samples the settings name.

Usage: timing_inputs.py <settings.yaml> <datasets dir>

Writes to standard output, for each sample of `timing` in the settings:
input (<dataset>/<sample>), reads_1, reads_2, options ("-" for empty).
The options are the sample's own flucut_options, else those of its
platform (`platform_options`).
"""

import csv
import os
import sys

import yaml


def main(argv):
  if len(argv) != 3:
    sys.exit(__doc__)
  with open(argv[1]) as f:
    settings = yaml.safe_load(f)
  by_platform = settings["platform_options"]
  for dataset, samples in settings["timing"].items():
    with open(os.path.join(argv[2], dataset, "samples.tsv"),
              newline="") as f:
      rows = {r["sample"]: r for r in csv.DictReader(f, delimiter="\t")}
    for sample in samples:
      r = rows[sample]
      platform = r.get("platform") or settings["platform_default"]
      options = r.get("flucut_options") or by_platform.get(platform, "")
      print("\t".join([dataset + "/" + sample, r["reads_1"],
                       r.get("reads_2") or "-", options or "-"]))


if __name__ == "__main__":
  main(sys.argv)
