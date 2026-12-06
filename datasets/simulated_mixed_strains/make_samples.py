#!/usr/bin/env python3
# (c) 2026 Giorgio Gonnella
"""Write samples.tsv of this dataset: the design of the simulated samples.

Four series (column series), which differ in the reads of a sample:

  reads_800               100 reads per segment
  reads_3200              400 reads per segment
  reads_32000             4000 reads per segment
  reads_32000_scarce_na   4000 reads per segment, 40 of the NA

Each series has every genome of genomes.tsv alone, and every pair of
PAIRS with the second (minor) strain at each share of MINOR_SHARES, at
each error rate of ERROR_RATES and with each seed of SEEDS. The minor
strain is simulated with the seed + 1000, and the reads of a mix are put
in an order of their own (mix_seed: the CRC-32 of the name of the sample
within its series), so that the reads of the minor strain are not at the
same places in every mix of one seed.

Usage: python3 make_samples.py > samples.tsv   (in this directory)
"""

import csv
import zlib

SERIES = [("reads_800", 100, ""), ("reads_3200", 400, ""),
          ("reads_32000", 4000, ""), ("reads_32000_scarce_na", 4000, "40")]
ERROR_RATES = [0.04, 0.08, 0.12]
SEEDS = [1, 2]
MINOR_SHARES = [0.5, 0.1, 0.05, 0.02, 0.01]
# (major, minor): strains of different subtypes, except the last pair (two
# H5N1 of one clade); the swine pair shares its internal genes and the
# subtype of its NA
PAIRS = [("ny04_h3n2", "vn12_h5n1"), ("vn12_h5n1", "ny04_h3n2"),
         ("vn12_h5n1", "km17_h7n9"), ("km17_h7n9", "vn13_h5n1"),
         ("ah15_h9n2", "vn12_h5n1"), ("km17_h7n9", "ah15_h9n2"),
         ("pr8_h1n1", "ny04_h3n2"), ("cl14_h1n2", "mx12_h3n2"),
         ("vn12_h5n1", "vn13_h5n1")]
# the options flucut is run with (no read is split: the subtypes are
# counted before)
FLUCUT_OPTIONS = "--chimeras keep"
COLUMNS = ["sample", "series", "genome", "minor_genome", "minor_share",
           "error_rate", "seed", "minor_seed", "mix_seed",
           "reads_per_segment", "na_reads", "flucut_options"]


def main():
  with open("genomes.tsv") as f:
    genomes = sorted(r["genome"] for r in csv.DictReader(
        (line for line in f if not line.startswith("#")), delimiter="\t"))
  samples = [(g, "", 0) for g in genomes]
  samples += [(major, minor, share) for major, minor in PAIRS
              for share in MINOR_SHARES]
  print("\t".join(COLUMNS))
  for series, reads, na_reads in SERIES:
    for major, minor, share in samples:
      for error_rate in ERROR_RATES:
        for seed in SEEDS:
          name = "%s_%s_%g_%g_%d" % (major, minor or "none", share,
                                     error_rate, seed)
          print("\t".join([
              "%s/%s" % (series, name), series, major, minor, "%g" % share,
              "%g" % error_rate, str(seed),
              str(seed + 1000) if minor else "",
              str(zlib.crc32(name.encode())) if minor else "",
              str(reads), na_reads, FLUCUT_OPTIONS]))


if __name__ == "__main__":
  main()
