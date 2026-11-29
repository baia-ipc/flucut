#!/usr/bin/env python3
"""Count the bases of mapped reads at every position of the references.

Usage:
  count_bases.py <references.fasta> <class.bam>...
Writes a TSV to the standard output: reference, position (1-based),
class (the BAM name without .bam), depth (A + C + G + T), A, C, G, T.
Primary and supplementary alignments are counted, secondary ones are
not; no base quality filter.
"""

import os
import sys

import pysam


def keep(read):
  return not (read.is_secondary or read.is_unmapped)


def main():
  if len(sys.argv) < 3:
    sys.exit(__doc__)
  print("reference\tposition\tclass\tdepth\tA\tC\tG\tT")
  for bam_path in sys.argv[2:]:
    cls = os.path.basename(bam_path)[:-len(".bam")]
    with pysam.AlignmentFile(bam_path) as bam:
      for name, length in zip(bam.references, bam.lengths):
        a, c, g, t = bam.count_coverage(name, 0, length,
                                        quality_threshold=0,
                                        read_callback=keep)
        for p in range(length):
          n = (a[p], c[p], g[p], t[p])
          if sum(n):
            print(name, p + 1, cls, sum(n), *n, sep="\t")


if __name__ == "__main__":
  main()
