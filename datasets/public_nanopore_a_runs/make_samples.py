#!/usr/bin/env python3
# (c) 2026 Giorgio Gonnella
"""Write samples.tsv of this dataset and the consensus genome of each run.

The runs are the Nanopore influenza A rows of public_protocol_runs,
public_runs_non_h5n1 and public_h5nx_runs. The genome of a run is the
concatenation of the amended consensus of its eight segments that IRMA wrote
for the untrimmed reads (<run>_<n>.fa or <run>_IRMA_<n>.fa), written to
references/public_nanopore_a_runs/consensus/<run>.fasta with the header
"<run> segment N". The expected subtype is the one IRMA names for the HA and
the NA of the run (the files A_HA_H5.fasta and A_NA_N1.fasta). A run whose
IRMA assembly has fewer than eight segments is left out and listed on
standard error.

Usage:
  make_samples.py [--root=DIR] [--out=FILE]

Options:
  --root=DIR  root of the data tree [default: ../../..]
  --out=FILE  the samples table [default: samples.tsv]
"""

import csv
import glob
import os
import re
import sys

from docopt import docopt

SHEETS = ["code/datasets/public_protocol_runs/samples.tsv",
          "code/datasets/public_runs_non_h5n1/samples.tsv",
          "code/datasets/public_h5nx_runs/samples.tsv"]
IRMA_DIR = "processed/IRMA/raw/public_runs"
CONSENSUS_DIR = "references/public_nanopore_a_runs/consensus"
SEGMENTS = range(1, 9)
COLUMNS = ["sample", "genome", "subtype", "platform", "project", "reads_1",
           "flucut_options", "genome_path", "expected_subtype_ha",
           "expected_subtype_na"]


def read_sheet(path):
  with open(path) as f:
    return list(csv.DictReader(f, delimiter="\t"))


def read_sequence(path):
  with open(path) as f:
    return "".join(l.strip() for l in f if not l.startswith(">")).upper()


def irma_subtypes(irma):
  """(HA, NA) subtype of the files A_HA_<H>.fasta and A_NA_<N>.fasta; an
  empty name where IRMA found no such segment."""
  names = {}
  for gene in ("HA", "NA"):
    files = glob.glob(os.path.join(irma, "A_%s_*.fasta" % gene))
    names[gene] = (re.search(r"_([HN]\d+)\.fasta$", files[0]).group(1)
                   if files else "")
  return names["HA"], names["NA"]


def write_consensus(irma, run, path):
  """The eight segments of the amended consensus as one FASTA; the number
  of segments found."""
  records = []
  for n in SEGMENTS:
    for name in ("%s_%d.fa" % (run, n), "%s_IRMA_%d.fa" % (run, n)):
      fa = os.path.join(irma, "amended_consensus", name)
      if os.path.exists(fa):
        records.append(">%s segment %d\n%s\n" % (run, n,
                                                   read_sequence(fa)))
        break
  os.makedirs(os.path.dirname(path), exist_ok=True)
  with open(path, "w") as out:
    out.writelines(records)
  return len(records)


def runs(root):
  """The Nanopore rows of the sheets whose subtype is not influenza B."""
  found = []
  for sheet in SHEETS:
    for row in read_sheet(os.path.join(root, sheet)):
      if row["platform"] == "nanopore" and row.get("subtype") != "B":
        found.append(row)
  return found


def main(args):
  root = os.path.abspath(os.path.join(os.path.dirname(
      os.path.abspath(__file__)), args["--root"]))
  rows, left_out = [], []
  for row in runs(root):
    run = row["sample"]
    irma = os.path.join(root, IRMA_DIR, run)
    path = os.path.join(root, CONSENSUS_DIR, run + ".fasta")
    if not os.path.isdir(os.path.join(irma, "tables")):
      left_out.append(run + " (no IRMA assembly)")
      continue
    if write_consensus(irma, run, path) < len(SEGMENTS):
      left_out.append(run + " (fewer than 8 segments)")
      continue
    ha, na = irma_subtypes(irma)
    if not (ha and na):
      left_out.append(run + " (no HA or NA subtype)")
      continue
    rows.append({"sample": run, "genome": run, "subtype": ha + na,
                 "platform": "nanopore", "project": row["project"],
                 "reads_1": row["reads_1"],
                 "flucut_options": row.get("flucut_options") or "",
                 "genome_path": "%s/%s.fasta" % (CONSENSUS_DIR, run),
                 "expected_subtype_ha": ha, "expected_subtype_na": na})
  with open(args["--out"], "w") as out:
    writer = csv.DictWriter(out, COLUMNS, delimiter="\t",
                            lineterminator="\n")
    writer.writeheader()
    writer.writerows(sorted(rows, key=lambda r: r["sample"]))
  print("%d runs written" % len(rows), file=sys.stderr)
  for run in left_out:
    print("left out: " + run, file=sys.stderr)


if __name__ == "__main__":
  main(docopt(__doc__))
