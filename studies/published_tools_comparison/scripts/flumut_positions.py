#!/usr/bin/env python3
"""FluMut's reading of every position of its database, and its checks.

The table of markers of FluMut's command line leaves out the positions
where no marker is detected (PB2-701, PA-38, HA 228 among them); this
runs the same steps as flumut.core.workflows.whole_workflow through
FluMut's Python API and writes, per sample, the amino acid at every
position of the database (the residue behind each mutation) and the
checks it raises (truncations, frameshifts). Run it with the Python of
the environment that has FluMut.

Usage: flumut_positions.py <consensus.fasta> <positions.tsv> <checks.tsv>

The headers of the FASTA file are <sample>_<segment>.
"""

import csv
import re
import sys

from flumut.core.analysis.checks import perform_checks
from flumut.core.analysis.models import Analysis
from flumut.core.analysis.preprocess import load_nucleotide_fasta
from flumut.core.analysis.scanner import analyse
from flumut.core.options import DatabaseOptions
from flumut.flumutdb import close_database, open_database

HEADER = re.compile(r"(?P<sample>.+)_(?P<segment>.+)")


def run_flumut(fasta):
  """the Analysis of the sequences of <fasta>; the database is open"""
  analysis = Analysis()
  with open(fasta) as f:
    load_nucleotide_fasta(analysis, f, HEADER)
  perform_checks(analysis)
  analyse(analysis, True)
  return analysis


def write_positions(analysis, path):
  with open(path, "w", newline="") as o:
    w = csv.writer(o, delimiter="\t", lineterminator="\n")
    w.writerow(["sample", "protein", "reference", "mutation", "position",
                "residue", "detected"])
    for s in analysis.samples.values():
      for p in s.positions:
        w.writerow([s.id, p.mapping.mutation.name.split(":")[0],
                    p.mapping.reference.name, p.mutation.name,
                    p.mapping.position, p.ammino_acid, int(p.is_detected)])


def write_checks(analysis, path):
  with open(path, "w", newline="") as o:
    w = csv.writer(o, delimiter="\t", lineterminator="\n")
    w.writerow(["sample", "check", "message"])
    for s in analysis.samples.values():
      for c in s.checks:
        w.writerow([s.id, type(c).__name__, getattr(c, "message", str(c))])


def main(argv):
  fasta, positions, checks = argv
  open_database(DatabaseOptions())
  analysis = run_flumut(fasta)
  write_positions(analysis, positions)
  write_checks(analysis, checks)
  close_database()


if __name__ == "__main__":
  main(sys.argv[1:])
