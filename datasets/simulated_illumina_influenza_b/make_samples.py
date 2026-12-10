#!/usr/bin/env python3
# (c) 2026 Giorgio Gonnella
"""Write samples.tsv of this dataset: the design of the simulated samples.

Genomes: the three influenza B genomes of simulated_influenza_b.

Factors (column factor):

  base         every genome, PAIRS_BASE read pairs, the full read length
  depth        the SERIES genome at DEPTHS read pairs (the base sample is
               the third depth)
  read_length  the SERIES genome at READ_LENGTHS bases, PAIRS_BASE pairs

flucut names the type of an influenza B sample ("B"), not its lineage:
that is the expected subtype of both genes; `subtype` adds the lineage,
where the genome has one.

Column series is yes for the samples of the SERIES genome.

Usage: python3 make_samples.py > samples.tsv   (in this directory)
"""

import csv
import os
import sys

PAIRS_BASE = 20000
FULL_READ_LENGTH = 151           # the longest read of the profile
DEPTHS = [1000, 5000]
READ_LENGTHS = [75, 100, 150]
SERIES = ["b_brisbane_60_2008"]
FLUCUT_OPTIONS = "-p illumina"
SET = "simulated_illumina_influenza_b"

COLUMNS = ["sample", "genome", "subtype", "factor", "series", "pairs",
           "read_length", "seed", "reads_1", "reads_2", "flucut_options",
           "truth", "genome_path", "expected_subtype_ha",
           "expected_subtype_na", "minor_genome", "minor_subtype",
           "minor_genome_path", "minor_fraction"]

here = os.path.dirname(os.path.abspath(__file__))


def genomes():
  """[(label, lineage)] of simulated_influenza_b/genomes.tsv; the lineage
  of the oldest genome is "before the two lineages diverged"."""
  path = os.path.join(here, "..", "simulated_influenza_b", "genomes.tsv")
  return [(r["label"], r["lineage"])
          for r in csv.DictReader(open(path), delimiter="\t")]


def subtype(lineage):
  return "B/" + lineage if lineage in ("Victoria", "Yamagata") else "B"


def row(sample, factor, genome, lineage, pairs, read_length):
  readsets = "datasets/%s/readsets/%s" % (SET, sample)
  return [sample, genome, subtype(lineage), factor,
          "yes" if genome in SERIES else "no",
          pairs, read_length, 1, readsets + "/reads_1.fastq.gz",
          readsets + "/reads_2.fastq.gz", FLUCUT_OPTIONS,
          readsets + "/pairs.tsv.gz",
          "references/simulated_influenza_b/genomes/%s.fasta" % genome,
          "B", "B", "", "", "", ""]


def rows():
  for genome, lineage in genomes():
    yield row("%s_n%d_r%d" % (genome, PAIRS_BASE, FULL_READ_LENGTH), "base",
              genome, lineage, PAIRS_BASE, FULL_READ_LENGTH)
    if genome not in SERIES:
      continue
    for pairs in DEPTHS:
      yield row("%s_n%d_r%d" % (genome, pairs, FULL_READ_LENGTH), "depth",
                genome, lineage, pairs, FULL_READ_LENGTH)
    for length in READ_LENGTHS:
      yield row("%s_n%d_r%d" % (genome, PAIRS_BASE, length), "read_length",
                genome, lineage, PAIRS_BASE, length)


if __name__ == "__main__":
  out = csv.writer(sys.stdout, delimiter="\t", lineterminator="\n")
  out.writerow(COLUMNS)
  for r in rows():
    out.writerow(r)
