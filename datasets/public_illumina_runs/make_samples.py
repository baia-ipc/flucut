#!/usr/bin/env python3
"""Write samples.tsv: the public paired Illumina runs on which DIPScan can
correct a consensus (it has reference genomes of H1N1, H3N2 and
B/Victoria): the four B/Victoria surveillance runs of
dipscan_surveillance_runs and the paired H1N1 and H3N2 runs of
public_runs_non_h5n1 that have IRMA runs.

Usage (from this directory):
  make_samples.py > samples.tsv

The IRMA runs of the second group exist already (irma_before_dir: IRMA on
the untrimmed reads; irma_after_dir: IRMA on the reads of flucut's default
output, whose reads with an internal deletion are cut at the deletion).
The four surveillance runs have none: they are run by the evaluation.
"""

import csv

ANALYSIS = ("literature/dipscan/dipscan_analysis/"
            "pasteur-cnrvir-dipscan_analysis-97bdf63/references")
REFERENCES = {"H1N1": "H1N1", "H3N2": "H3N2", "B/Victoria": "VIC"}
OTHERS = ["SRR11445844", "SRR9678394", "SRR15886377"]
COLUMNS = ["sample", "label", "subtype", "reads_1", "reads_2",
           "reference_path", "irma_before_dir", "irma_after_dir",
           "after_reads"]


def table(path):
  with open(path) as f:
    return list(csv.DictReader(f, delimiter="\t"))


def main():
  rows = []
  for r in table("../dipscan_surveillance_runs/samples.tsv"):
    rows.append([r["sample"], r["label"], r["subtype"], r["reads_1"],
                 r["reads_2"], f"{ANALYSIS}/VIC_full_genome.fasta", "", "",
                 "without the deletion category"])
  for r in table("../public_runs_non_h5n1/samples.tsv"):
    if r["sample"] in OTHERS:
      rows.append([r["sample"], "", r["subtype"], r["reads_1"],
                   r["reads_2"],
                   f"{ANALYSIS}/{REFERENCES[r['subtype']]}_full_genome.fasta",
                   r["irma_untrimmed_dir"], r["irma_dir"],
                   "deletion reads cut"])
  print(*COLUMNS, sep="\t")
  for row in sorted(rows):
    print(*row, sep="\t")


if __name__ == "__main__":
  main()
