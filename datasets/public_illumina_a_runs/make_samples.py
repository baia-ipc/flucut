#!/usr/bin/env python3
# (c) 2026 Giorgio Gonnella
"""Write samples.tsv of this dataset and the consensus genome of each run.

The runs are the Illumina rows of public_protocol_runs/samples.tsv (the
H5N1 runs, group h5n1), the Illumina rows of public_runs_non_h5n1/samples.tsv
and the run SRR34913296 (group other). The genome of a run is the
concatenation of the amended consensus of its eight segments that IRMA wrote
for the untrimmed reads, written to
references/public_illumina_a_runs/consensus/<run>.fasta with the header
"<run> segment N". The expected subtype is the one IRMA names for the HA and
the NA of the run (the files A_HA_H5.fasta and A_NA_N1.fasta). A run whose
IRMA assembly is not finished is left out and listed on standard error.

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
import subprocess
import sys

from docopt import docopt

SHEETS = [("code/datasets/public_protocol_runs/samples.tsv", "h5n1"),
          ("code/datasets/public_runs_non_h5n1/samples.tsv", "other")]
EXTRA_RUNS = ["SRR34913296"]      # a further Illumina run, grouped with the others
EXTRA_GROUP = "other"
IRMA_DIR = "processed/IRMA/raw/public_runs"
READS_DIR = "datasets/public_runs/readsets"
CONSENSUS_DIR = "references/public_illumina_a_runs/consensus"
FLUCUT_OPTIONS = "-p illumina"
SEGMENTS = range(1, 9)

COLUMNS = ["sample", "genome", "subtype", "factor", "series", "pairs",
           "read_length", "reads_1", "reads_2", "flucut_options",
           "genome_path", "expected_subtype_ha", "expected_subtype_na",
           "minor_genome", "minor_subtype", "minor_genome_path",
           "minor_fraction", "project"]


def read_sheet(path):
  with open(path) as f:
    return list(csv.DictReader(f, delimiter="\t"))


def runs(root):
  """[(run, group, project)] in the order of the sheets."""
  found = []
  for sheet, group in SHEETS:
    for row in read_sheet(os.path.join(root, sheet)):
      if row["platform"] == "illumina":
        found.append((row["sample"], group, row["project"]))
  for run in EXTRA_RUNS:
    found.append((run, EXTRA_GROUP, "PRJNA1102327"))
  return found


def read_sequence(path):
  with open(path) as f:
    return "".join(l.strip() for l in f if not l.startswith(">")).upper()


def irma_subtypes(irma):
  """(HA, NA) subtype of the files A_HA_<H>.fasta and A_NA_<N>.fasta."""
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
    fa = os.path.join(irma, "amended_consensus", "%s_%d.fa" % (run, n))
    if os.path.exists(fa):
      records.append(">%s segment %d\n%s\n" % (run, n, read_sequence(fa)))
  os.makedirs(os.path.dirname(path), exist_ok=True)
  with open(path, "w") as out:
    out.writelines(records)
  return len(records)


def reads_summary(path):
  """(read pairs, length of the first read) of a FASTQ."""
  lines = subprocess.run("zcat %s | wc -l" % path, shell=True, check=True,
                         capture_output=True, text=True).stdout
  first = subprocess.run("zcat %s | sed -n 2p" % path, shell=True,
                         capture_output=True, text=True).stdout.strip()
  return int(lines) // 4, len(first)


def sample_row(root, run, group, project, subtypes):
  ha, na = subtypes
  reads_1 = "%s/%s/%s_1.fastq.gz" % (READS_DIR, run, run)
  reads_2 = "%s/%s/%s_2.fastq.gz" % (READS_DIR, run, run)
  pairs, length = reads_summary(os.path.join(root, reads_1))
  return {"sample": run, "genome": run, "subtype": ha + na, "factor": group,
          "series": "no", "pairs": pairs, "read_length": length,
          "reads_1": reads_1, "reads_2": reads_2,
          "flucut_options": FLUCUT_OPTIONS,
          "genome_path": "%s/%s.fasta" % (CONSENSUS_DIR, run),
          "expected_subtype_ha": ha, "expected_subtype_na": na,
          "minor_genome": "", "minor_subtype": "", "minor_genome_path": "",
          "minor_fraction": "", "project": project}


def main(args):
  root = os.path.abspath(os.path.join(os.path.dirname(
      os.path.abspath(__file__)), args["--root"]))
  rows, missing = [], []
  for run, group, project in runs(root):
    irma = os.path.join(root, IRMA_DIR, run)
    if not os.path.isdir(os.path.join(irma, "tables")):
      missing.append(run)
      continue
    path = os.path.join(root, CONSENSUS_DIR, run + ".fasta")
    if write_consensus(irma, run, path) < len(SEGMENTS):
      missing.append(run + " (fewer than 8 segments)")
    rows.append(sample_row(root, run, group, project, irma_subtypes(irma)))
  with open(args["--out"], "w") as out:
    writer = csv.DictWriter(out, COLUMNS, delimiter="\t",
                            lineterminator="\n")
    writer.writeheader()
    writer.writerows(sorted(rows, key=lambda r: (r["factor"], r["sample"])))
  print("%d runs written" % len(rows), file=sys.stderr)
  for run in missing:
    print("no IRMA assembly: " + run, file=sys.stderr)


if __name__ == "__main__":
  main(docopt(__doc__))
