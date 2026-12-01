#!/usr/bin/env python3
# (c) 2026 Giorgio Gonnella
"""Write samples.tsv of this dataset: every barcode directory of the runs
of RUNS (MinKNOW fastq_pass directories), with the label of the sample,
and its role: `inhouse_nanopore` for a barcode that is a sample of that
dataset, `other` for the rest of the run.

Usage: python3 make_samples.py > samples.tsv   (in this directory)
"""

import csv
import os
import re

RAW = "/storage/virology/flu_sequencing/raw_data"
RUNS = {
    "20240903_Influenza_Run_30_R10":
        "20240903_1610_X2_FAZ94192_bdd77e87",
    "20250703_Influenza_Run_24_R10":
        "20250703_1505_X1_FBA01140_c9d13f75",
}
INHOUSE = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..",
                       "inhouse_nanopore", "samples.tsv")


def label(run, barcode):
  m = re.match(r"(\d{4})(\d{2})(\d{2})_Influenza_Run_(\d+)", run)
  return "%s-%s-%s Run %s bc%s" % (m.group(1), m.group(2), m.group(3),
                                   m.group(4), barcode[len("barcode"):])


def main():
  with open(INHOUSE) as f:
    inhouse = {r["sample"] for r in csv.DictReader(f, delimiter="\t")}
  print("sample\tlabel\trun\tbarcode\trole\treads_1")
  for run, flowcell in sorted(RUNS.items()):
    parent = os.path.join(RAW, run, run, flowcell, "fastq_pass")
    for barcode in sorted(os.listdir(parent)):
      if not re.fullmatch(r"barcode\d+", barcode):
        continue
      sample = "%s/%s" % (run, barcode)
      print("\t".join([sample, label(run, barcode), run, barcode,
                       "inhouse_nanopore" if sample in inhouse else "other",
                       os.path.join(parent, barcode)]))


if __name__ == "__main__":
  main()
