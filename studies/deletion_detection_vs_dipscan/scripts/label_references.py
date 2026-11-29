#!/usr/bin/env python3
"""
Write a reference genome of DIPScan with a description flucut reads the
type and the segment of each record from.

The records are named <genome>_seg<k>_<gene> (e.g. H1N1_seg1_PB2,
B_Austria_1359417_2021_seg1_PB2). A record of influenza B (its name
begins with "B_") gets "Influenza B virus segment <n>", one of influenza
A "segment <n>", where <n> is the number of its gene in the numbering of
its type: influenza A numbers PB2 1 and PB1 2, influenza B numbers PB1 1
and PB2 2 (as IRMA and flucut do). The sequences are not changed.

Usage:
    label_references.py <references.fasta>

Writes the FASTA to the standard output.
"""

import re
import sys

NUMBER = {
  "A": {"PB2": 1, "PB1": 2, "PA": 3, "HA": 4, "NP": 5, "NA": 6, "MP": 7,
     "M": 7, "NS": 8},
  "B": {"PB1": 1, "PB2": 2, "PA": 3, "HA": 4, "NP": 5, "NA": 6, "MP": 7,
     "M": 7, "NS": 8},
}


def label(name: str) -> str:
  gene = re.search(r"_seg\d_([A-Z0-9]+)$", name)
  if not gene:
    sys.exit("cannot read the gene of %s" % name)
  virus = "B" if name.startswith("B_") else "A"
  number = NUMBER[virus][gene.group(1)]
  if virus == "B":
    return "%s Influenza B virus segment %d" % (name, number)
  return "%s segment %d" % (name, number)


def main() -> None:
  if len(sys.argv) != 2:
    sys.exit(__doc__)
  for line in open(sys.argv[1]):
    if line.startswith(">"):
      print(">" + label(line[1:].split()[0]))
    else:
      sys.stdout.write(line)


if __name__ == "__main__":
  main()
