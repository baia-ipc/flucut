#!/usr/bin/env python3
"""Write samples.tsv: the influenza B runs of sra_subset.tsv, with their
reads (reads/<run>/) and labels. Paths are relative to this directory.

Usage (from this directory):
  make_samples.py > samples.tsv
"""

import csv
import sys

COLUMNS = ["sample", "label", "subtype", "platform", "flucut_options",
           "chosen_as", "curators_segments", "dipscan_segments",
           "dipscan_max_delvg_share", "read_pairs", "reads_1", "reads_2"]


def main():
  rows = [r for r in csv.DictReader(open("sra_subset.tsv"), delimiter="\t")
          if r["subtype"].startswith("B/")]
  out = csv.writer(sys.stdout, delimiter="\t", lineterminator="\n")
  out.writerow(COLUMNS)
  for r in sorted(rows, key=lambda r: r["run_accession"]):
    run = r["run_accession"]
    out.writerow([run, r["sample"], r["subtype"], "illumina", "-p illumina",
                  r["chosen_as"], r["manual_defective_segments"],
                  r["dipscan_defective_segments"],
                  r["dipscan_max_delvg_share"], r["read_pairs"],
                  f"reads/{run}/{run}_1.fastq.gz",
                  f"reads/{run}/{run}_2.fastq.gz"])


if __name__ == "__main__":
  main()
