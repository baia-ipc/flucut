#!/usr/bin/env python3
"""Write samples.tsv: the simulated paired Illumina samples of
dipscan_simulated_mixtures (subset simulated_1pc) whose deletion
coordinates in deletions.tsv are those of the reference genome DIPScan
uses (11 genomes x 10 mixtures = 110 samples).

Usage (from this directory):
  make_samples.py > samples.tsv

mixture is the percentage of the reads from the genome with the deletion.
"""

import csv

SOURCE = "../dipscan_simulated_mixtures"
COLUMNS = ["sample", "genome", "subtype", "mixture", "reads_1", "reads_2",
           "reference_path"]


def reference_genomes():
  with open(f"{SOURCE}/deletions.tsv") as f:
    rows = csv.DictReader((x for x in f if not x.startswith("#")),
                          delimiter="\t")
    return {r["genome"] for r in rows if r["coordinates"] == "reference"}


def main():
  keep = reference_genomes()
  with open(f"{SOURCE}/samples.tsv") as f:
    rows = [r for r in csv.DictReader(f, delimiter="\t")
            if r["subset"] == "simulated_1pc" and r["genome"] in keep]
  print(*COLUMNS, sep="\t")
  for r in sorted(rows, key=lambda r: r["sample"]):
    print(r["sample"], r["genome"], r["subtype"],
          round(float(r["delvg_read_share"]) * 100), r["reads_1"],
          r["reads_2"], r["reference_path"], sep="\t")


if __name__ == "__main__":
  main()
