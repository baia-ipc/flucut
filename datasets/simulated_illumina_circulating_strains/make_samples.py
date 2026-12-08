#!/usr/bin/env python3
# (c) 2026 Giorgio Gonnella
"""Write a samples table of this dataset: the design of the simulated samples.

Genomes: those of genomes.tsv (three recent influenza A viruses).

Factors (column factor), for every genome:

  base         PAIRS_BASE read pairs, the full read length
  depth        DEPTHS read pairs (the base sample is the third depth)
  read_length  READ_LENGTHS bases, PAIRS_BASE pairs

Every genome is a series genome (column series is yes). The seed of every
sample is 1. The columns of a mixture (minor_*) are empty: there is none.

Usage: python3 make_samples.py [<flucut options>] > samples.tsv
  (in this directory; the options are written to column flucut_options,
  default "-p illumina")
"""

import csv
import os
import sys

PAIRS_BASE = 20000
FULL_READ_LENGTH = 151           # the longest read of the profile
DEPTHS = [1000, 5000]
READ_LENGTHS = [75, 100, 150]
SET = "simulated_illumina_circulating_strains"

COLUMNS = ["sample", "genome", "subtype", "factor", "series", "pairs",
           "read_length", "seed", "reads_1", "reads_2", "flucut_options",
           "truth", "genome_path", "expected_subtype_ha",
           "expected_subtype_na", "minor_genome", "minor_subtype",
           "minor_genome_path", "minor_fraction"]

here = os.path.dirname(os.path.abspath(__file__))


def genomes():
  with open(os.path.join(here, "genomes.tsv")) as f:
    return [(r["label"], r["subtype"])
            for r in csv.DictReader(f, delimiter="\t")]


def row(label, subtype, factor, pairs, read_length, options):
  sample = "%s_n%d_r%d" % (label, pairs, read_length)
  readsets = "datasets/%s/readsets/%s" % (SET, sample)
  return [sample, label, subtype, factor, "yes", pairs, read_length, 1,
          readsets + "/reads_1.fastq.gz", readsets + "/reads_2.fastq.gz",
          options, readsets + "/pairs.tsv.gz",
          "references/%s/genomes/%s.fasta" % (SET, label),
          subtype.split("N")[0], "N" + subtype.split("N")[1],
          "", "", "", ""]


def rows(options):
  for label, subtype in genomes():
    yield row(label, subtype, "base", PAIRS_BASE, FULL_READ_LENGTH, options)
    for pairs in DEPTHS:
      yield row(label, subtype, "depth", pairs, FULL_READ_LENGTH, options)
    for length in READ_LENGTHS:
      yield row(label, subtype, "read_length", PAIRS_BASE, length, options)


if __name__ == "__main__":
  out = csv.writer(sys.stdout, delimiter="\t", lineterminator="\n")
  out.writerow(COLUMNS)
  for r in rows(sys.argv[1] if len(sys.argv) > 1 else "-p illumina"):
    out.writerow(r)
