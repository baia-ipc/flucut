#!/usr/bin/env python3
# (c) 2026 Giorgio Gonnella
"""Genomes with an internal deletion of a given length in every segment.

From each complete genome given (eight segments with their termini), and
for each deletion length, a genome is written in which every segment
lacks one stretch of that length. The stretch is drawn at random in the
segment, with at least --margin bases kept on each side, so that both
flanks of a read are longer than the primers and the probes of flucut:
a deletion next to a segment end is missed for another reason (the end
of the read is not located) and is not measured here.

Outputs, in <outdir>:
  <genome>.del<length>.fasta   the genome with the deletions
  deletions.tsv                genome, length, segment record, segment
                               length, first and last base deleted
                               (1-based, inclusive)

Usage:
  deletion-reads make-genomes <outdir> <lengths> <seed> <genome.fasta>...
      [--margin N]

<lengths>: comma-separated deletion lengths. The genome name is the
file name up to its first dot.
"""

import argparse
import os
import random


def read_fasta(path):
  records, name, seq = [], None, []
  with open(path) as f:
    for line in f:
      line = line.rstrip("\n")
      if line.startswith(">"):
        if name is not None:
          records.append((name, "".join(seq)))
        name, seq = line[1:], []
      elif line:
        seq.append(line)
  if name is not None:
    records.append((name, "".join(seq)))
  return records


def main():
  p = argparse.ArgumentParser()
  p.add_argument("outdir")
  p.add_argument("lengths")
  p.add_argument("seed", type=int)
  p.add_argument("genomes", nargs="+")
  p.add_argument("--margin", type=int, default=200)
  a = p.parse_args()
  lengths = [int(x) for x in a.lengths.split(",")]
  os.makedirs(a.outdir, exist_ok=True)
  rng = random.Random(a.seed)
  with open(os.path.join(a.outdir, "deletions.tsv"), "w") as table:
    table.write("genome\tlength\trecord\tsegment_length\tfirst\tlast\n")
    for path in a.genomes:
      genome = os.path.basename(path).split(".")[0]
      records = read_fasta(path)
      for length in lengths:
        out = os.path.join(a.outdir, f"{genome}.del{length}.fasta")
        with open(out, "w") as f:
          for header, seq in records:
            start = rng.randint(a.margin, len(seq) - a.margin - length)
            f.write(f">{header}\n{seq[:start] + seq[start + length:]}\n")
            table.write(f"{genome}\t{length}\t{header.split()[0]}"
                        f"\t{len(seq)}\t{start + 1}\t{start + length}\n")


if __name__ == "__main__":
  main()
