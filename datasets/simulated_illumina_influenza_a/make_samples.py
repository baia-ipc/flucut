#!/usr/bin/env python3
# (c) 2026 Giorgio Gonnella
"""Write samples.tsv of this dataset: the design of the simulated samples.

Genomes: the 17 natural influenza A genomes of simulated_mixed_strains and
the 16 constructed genomes of references/subtype_panel_genomes (the HA of
H1 to H16 and the NA of N1 to N9 with the internal genes of
A/Puerto Rico/8/1934).

Factors (column factor):

  base         every genome, PAIRS_BASE read pairs, the full read length
  depth        the SERIES genomes at DEPTHS read pairs (the base sample is
               the third depth)
  read_length  the SERIES genomes at READ_LENGTHS bases, PAIRS_BASE pairs
  mixture      each pair of MIXTURES at the shares MINOR_SHARES of the
               second (minor) genome, PAIRS_BASE pairs in all

Column series is yes for the samples of the SERIES genomes (the samples
the tables by depth and by read length are made of).

Usage: python3 make_samples.py > samples.tsv   (in this directory)
"""

import csv
import os
import sys

PAIRS_BASE = 20000
FULL_READ_LENGTH = 151           # the longest read of the profile
DEPTHS = [1000, 5000]
READ_LENGTHS = [75, 100, 150]
SERIES = ["pr8_h1n1", "ny04_h3n2", "vn12_h5n1"]
MIXTURES = [("pr8_h1n1", "ny04_h3n2"), ("vn12_h5n1", "km17_h7n9"),
            ("cl14_h1n2", "nl11_h7n7")]
MINOR_SHARES = [0.5, 0.1, 0.01]
FLUCUT_OPTIONS = "-p illumina"
SET = "simulated_illumina_influenza_a"

COLUMNS = ["sample", "genome", "subtype", "factor", "series", "pairs",
           "read_length", "seed", "reads_1", "reads_2", "flucut_options",
           "truth", "genome_path", "expected_subtype_ha",
           "expected_subtype_na", "minor_genome", "minor_subtype",
           "minor_genome_path", "minor_fraction"]

here = os.path.dirname(os.path.abspath(__file__))
benchmark = os.path.join(here, "..", "..", "benchmark", "reference_choice")


def read_table(path):
  lines = [l for l in open(path) if not l.startswith("#")]
  return list(csv.DictReader(lines, delimiter="\t"))


def genomes():
  """{label: (subtype, genome file from the root of the data tree)}"""
  found = {}
  for r in read_table(os.path.join(here, "..", "simulated_mixed_strains",
                                   "genomes.tsv")):
    found[r["genome"]] = (r["subtype"], "references/simulated_mixed_strains/"
                          + r["fasta"])
  for r in read_table(os.path.join(benchmark,
                                   "subtype_panel_genomes.tsv")):
    found["panel_" + r["label"]] = (
        r["subtype"], "references/subtype_panel_genomes/%s.fasta" % r["label"])
  return found


def row(sample, factor, genome, table, pairs, read_length, seed=1,
        minor=None, share=""):
  subtype, path = table[genome]
  readsets = "datasets/%s/readsets/%s" % (SET, sample)
  minor_values = ["", "", "", ""]
  if minor:
    minor_values = [minor, table[minor][0], table[minor][1], share]
  return [sample, genome, subtype, factor,
          "yes" if genome in SERIES else "no", pairs, read_length, seed,
          readsets + "/reads_1.fastq.gz", readsets + "/reads_2.fastq.gz",
          FLUCUT_OPTIONS, readsets + "/pairs.tsv.gz", path,
          subtype.split("N")[0], "N" + subtype.split("N")[1]] + minor_values


def rows():
  table = genomes()
  for genome in table:
    yield row("%s_n%d_r%d" % (genome, PAIRS_BASE, FULL_READ_LENGTH), "base",
              genome, table, PAIRS_BASE, FULL_READ_LENGTH)
  for genome in SERIES:
    for pairs in DEPTHS:
      yield row("%s_n%d_r%d" % (genome, pairs, FULL_READ_LENGTH), "depth",
                genome, table, pairs, FULL_READ_LENGTH)
    for length in READ_LENGTHS:
      yield row("%s_n%d_r%d" % (genome, PAIRS_BASE, length), "read_length",
                genome, table, PAIRS_BASE, length)
  for major, minor in MIXTURES:
    for share in MINOR_SHARES:
      sample = "mix_%s_%s_%d" % (major, minor, round(share * 100))
      yield row(sample, "mixture", major, table, PAIRS_BASE,
                FULL_READ_LENGTH, minor=minor, share=share)


if __name__ == "__main__":
  out = csv.writer(sys.stdout, delimiter="\t", lineterminator="\n")
  out.writerow(COLUMNS)
  for r in rows():
    out.writerow(r)
