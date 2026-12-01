#!/usr/bin/env python3
"""Write deletions.tsv: the deletion simulated in each genome of DIPScan's
simulations, from the analysis repository published with DIPScan.

Usage:
  make_deletions.py <analysis_repo> > deletions.tsv

<analysis_repo> is the unpacked dipscan_analysis release (Zenodo 20511607,
v0.2): publication/dipscan_analysis/pasteur-cnrvir-dipscan_analysis-97bdf63.

For the genomes of its truth table (other_tools/truth.tsv) the positions
are those of the table, on the reference genome. For the others the
seeded draw of simulations/random_dips.py is repeated on the consensus
the genome was simulated from (simulations/data/consensus/<id>.fasta):
the positions are then on that consensus. The number of substitutions is
the seeded draw of simulations/random_mutations.py, for every genome.
"""

import csv
import os
import random
import sys

HEADER = """\
# The deletion simulated in each genome of the DIPScan simulations
# (https://github.com/pasteur-cnrvir/dipscan_analysis, commit a49d1a3).
# positions: first and last deleted base (1-based).
# coordinates: "reference" = positions on the reference genome, from
#   other_tools/truth.tsv; "consensus" = positions on the consensus of
#   the sample, obtained by repeating the seeded draw of
#   simulations/random_dips.py (these four genomes are not in truth.tsv;
#   the same draw gives the truth.tsv positions of the other eleven to
#   within 10 bases, the shift between consensus and reference).
# substitutions: number of substitutions added to the segment with the
#   deletion, from the seeded draw of simulations/random_mutations.py.
"""
SUBTYPES = {"H1N1": "H1N1", "H3N2": "H3N2", "B": "B/Victoria"}


def read_fasta(path):
  """(header, sequence) of each record"""
  records, header, seq = [], None, []
  for line in open(path):
    line = line.strip()
    if line.startswith(">"):
      if header is not None:
        records.append((header, "".join(seq)))
      header, seq = line[1:], []
    else:
      seq.append(line)
  records.append((header, "".join(seq)))
  return records


def draw(genome, records):
  """segment record name, first and last deleted base (1-based, on the
  consensus) and number of substitutions, as DIPScan's scripts drew them"""
  random.seed(int(genome))
  segment = random.choice(["PB2", "PB1", "PA"])
  header, seq = next(r for r in records if segment in r[0])
  start = random.randint(0, len(seq) - 1)
  end = random.randint(start, len(seq) - 1)
  random.seed(int(genome))
  substitutions = random.choice(range(1, 11))
  return header.split()[1], start + 1, end + 1, substitutions


def main(repo):
  truth = {r["ID"]: r for r in csv.DictReader(
      open(os.path.join(repo, "other_tools", "truth.tsv")), delimiter="\t")}
  folder = os.path.join(repo, "simulations", "data", "consensus")
  out = sys.stdout
  out.write(HEADER)
  out.write("genome\tsubtype\tsegment\tpositions\tdeletion_length\t"
            "substitutions\tcoordinates\n")
  for name in sorted(os.listdir(folder)):
    genome = name.removesuffix(".fasta")
    segment, first, last, substitutions = draw(
        genome, read_fasta(os.path.join(folder, name)))
    coordinates = "consensus"
    if genome in truth:
      segment = truth[genome]["Segment"]
      first, last = (int(x) for x in truth[genome]["Positions"].split("-"))
      coordinates = "reference"
    subtype = SUBTYPES[segment.split("_")[0]]
    out.write(f"{genome}\t{subtype}\t{segment}\t{first}-{last}\t"
              f"{last - first + 1}\t{substitutions}\t{coordinates}\n")


if __name__ == "__main__":
  if len(sys.argv) != 2:
    sys.exit(__doc__)
  main(sys.argv[1])
