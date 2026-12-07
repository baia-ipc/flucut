#!/usr/bin/env python3
# (c) 2026 Giorgio Gonnella
"""Simulate the reads of the samples of a table with `read-simulation
simulate-illumina` (and mix_pairs.py for the mixtures of two genomes).

Columns used: sample, genome_path, pairs, read_length, seed, reads_1 (the
readsets directory is its folder) and, for a mixture, minor_genome_path
and minor_fraction. A read length of FULL_READ_LENGTH is the full length
of the profile (no --read-length). A sample whose reads_1 exists is not
made again. A mixture is made from two simulations, the minor one with
seed + 1000 and a number of pairs of its share of the sample; they are
made in <root>/scratch/ and removed.

Usage: simulate_samples.py <samples.tsv> <data root> <virus a|b> <profile>
  (`read-simulation` and `reseq` are on the PATH; the reads of the sample
  are written to the directory of its reads_1, below the data root)
"""

import csv
import os
import shutil
import subprocess
import sys

FULL_READ_LENGTH = "151"
here = os.path.dirname(os.path.abspath(__file__))


def simulate(genome, outdir, pairs, length, seed, virus, profile):
  command = ["read-simulation", "simulate-illumina", genome, outdir,
             "--profile", profile, "--pairs", str(pairs), "--seed",
             str(seed), "--virus", virus, "--threads", "1"]
  if length != FULL_READ_LENGTH:
    command += ["--read-length", length]
  subprocess.run(command, check=True, stdout=subprocess.DEVNULL)


def make_mixture(row, root, virus, profile):
  pairs = int(row["pairs"])
  minor = round(pairs * float(row["minor_fraction"]))
  scratch = os.path.join(root, "scratch", "illumina_mix", row["sample"])
  parts = [("major", row["genome_path"], pairs - minor, int(row["seed"])),
           ("minor", row["minor_genome_path"], minor,
            int(row["seed"]) + 1000)]
  for name, genome, n, seed in parts:
    simulate(os.path.join(root, genome), os.path.join(scratch, name), n,
             row["read_length"], seed, virus, profile)
  outdir = os.path.dirname(os.path.join(root, row["reads_1"]))
  subprocess.run([sys.executable, os.path.join(here, "mix_pairs.py"),
                  outdir, row["seed"], os.path.join(scratch, "major"),
                  os.path.join(scratch, "minor")], check=True)
  shutil.rmtree(scratch)


def main(argv):
  if len(argv) != 4:
    sys.exit(__doc__)
  table, root, virus, profile = argv
  for row in csv.DictReader(open(table), delimiter="\t"):
    reads_1 = os.path.join(root, row["reads_1"])
    if os.path.exists(reads_1) and \
       os.path.exists(os.path.join(os.path.dirname(reads_1),
                                   "pairs.tsv.gz")):
      continue
    outdir = os.path.dirname(reads_1)
    shutil.rmtree(outdir, ignore_errors=True)
    if row.get("minor_genome_path"):
      make_mixture(row, root, virus, profile)
    else:
      simulate(os.path.join(root, row["genome_path"]), outdir, row["pairs"],
               row["read_length"], row["seed"], virus, profile)
    print("made", row["sample"], flush=True)


if __name__ == "__main__":
  main(sys.argv[1:])
