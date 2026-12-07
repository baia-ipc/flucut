#!/usr/bin/env python3
# (c) 2026 Giorgio Gonnella
"""Put the read pairs of two simulations (read-simulation simulate-illumina)
into one sample, in random order.

The pairs of the first simulation are named a_<pair>, those of the second
b_<pair>. Writes reads_1.fastq.gz, reads_2.fastq.gz and pairs.tsv.gz (the
truth of the pairs, with a last column `source`: major or minor) to
<outdir>. The first simulation is the major genome of the sample, the
second the minor one.

Usage: mix_pairs.py <outdir> <seed> <major simulation> <minor simulation>
"""

import gzip
import os
import random
import sys


def read_fastq(path, tag):
  """The records of a FASTQ file, each as one string, the read name
  carrying the tag."""
  records = []
  with gzip.open(path, "rt") as f:
    while True:
      name = f.readline()
      if not name:
        return records
      rest = [f.readline() for _ in range(3)]
      records.append("@%s_%s%s" % (tag, name[1:].split("/")[0].rstrip("\n"),
                                   "\n") + "".join(rest))


def read_truth(path, tag, source):
  with gzip.open(path, "rt") as f:
    header = f.readline().rstrip("\n")
    rows = [line.rstrip("\n").split("\t", 1) for line in f]
  return header, [("%s_%s" % (tag, a), b, source) for a, b in rows]


def main(argv):
  if len(argv) != 4:
    sys.exit(__doc__)
  outdir, seed, major, minor = argv[0], int(argv[1]), argv[2], argv[3]
  os.makedirs(outdir, exist_ok=True)
  sources = [("a", major, "major"), ("b", minor, "minor")]
  reads = {1: [], 2: []}
  truth = []
  for tag, directory, source in sources:
    for mate in (1, 2):
      reads[mate] += read_fastq(
          os.path.join(directory, "reads_%d.fastq.gz" % mate), tag)
    header, rows = read_truth(os.path.join(directory, "pairs.tsv.gz"), tag,
                              source)
    truth += rows
  order = list(range(len(truth)))
  random.Random(seed).shuffle(order)
  for mate in (1, 2):
    assert len(reads[mate]) == len(truth)
    with gzip.open(os.path.join(outdir, "reads_%d.fastq.gz" % mate),
                   "wt", compresslevel=6) as out:
      out.writelines(reads[mate][i] for i in order)
  with gzip.open(os.path.join(outdir, "pairs.tsv.gz"), "wt",
                 compresslevel=6) as out:
    out.write(header + "\tsource\n")
    for i in order:
      name, rest, source = truth[i]
      out.write("%s\t%s\t%s\n" % (name, rest, source))


if __name__ == "__main__":
  main(sys.argv[1:])
