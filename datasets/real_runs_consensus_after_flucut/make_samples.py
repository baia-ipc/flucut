#!/usr/bin/env python3
# (c) 2026 Giorgio Gonnella
"""Write samples.tsv of this dataset and the consensus genome of each sample.

The samples are those of inhouse_nanopore (factor nanopore) and of
public_illumina_arm_runs (factor illumina). The genome of a sample is the
concatenation of the amended consensus of its eight segments that IRMA wrote
for the reads flucut trimmed (the irma_dir of the sheets), written to
references/real_runs_consensus_after_flucut/consensus/<sample>.fasta with the
header "<sample> segment N"; a slash of the sample name becomes an
underscore in the file name. The expected subtype is the one IRMA names for
the HA and the NA (the files A_HA_H5.fasta and A_NA_N1.fasta). The flucut
run of the untrimmed reads is made by the study, on the reads of every
sample with the flucut of the repository; the number of reads of a Nanopore
sample is read from the flucut_dir of its sheet. A sample whose IRMA assembly
or flucut run on the sheet is missing is left out and listed on standard
error.

Usage:
  make_samples.py [--root=DIR] [--out=FILE]

Options:
  --root=DIR  root of the data tree [default: ../../..]
  --out=FILE  the samples table [default: samples.tsv]
"""

import csv
import glob
import gzip
import json
import os
import re
import sys

from docopt import docopt

# sheet, factor, flucut options, and whether the number of reads comes from
# the flucut run of the sheet (its flucut_dir); if not, from the reads file.
# The study runs flucut on the reads of every sample.
SHEETS = [("code/datasets/inhouse_nanopore/samples.tsv", "nanopore", "",
           True),
          ("code/datasets/public_illumina_arm_runs/samples.tsv", "illumina",
           "-p illumina", False)]
CONSENSUS_DIR = "references/real_runs_consensus_after_flucut/consensus"
SEGMENTS = range(1, 9)

COLUMNS = ["sample", "genome", "subtype", "factor", "series", "pairs",
           "read_length", "reads_1", "reads_2", "flucut_options",
           "flucut_dir", "genome_path", "expected_subtype_ha",
           "expected_subtype_na", "minor_genome", "minor_subtype",
           "minor_genome_path", "minor_fraction"]


def read_sheet(path):
  with open(path) as f:
    return list(csv.DictReader(f, delimiter="\t"))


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


def consensus_files(irma):
  """{segment number: path} of the amended consensus of an IRMA run: the
  files whose name ends in _<n>.fa."""
  found = {}
  for path in glob.glob(os.path.join(irma, "amended_consensus", "*.fa")):
    m = re.search(r"_(\d)\.fa$", path)
    if m:
      found[int(m.group(1))] = path
  return found


def write_consensus(irma, sample, path):
  """The segments of the amended consensus as one FASTA; their number."""
  files = consensus_files(irma)
  os.makedirs(os.path.dirname(path), exist_ok=True)
  with open(path, "w") as out:
    for n in SEGMENTS:
      if n in files:
        out.write(">%s segment %d\n%s\n" % (sample, n,
                                           read_sequence(files[n])))
  return len(files)


def reads_of(flucut_dir):
  """(reads, median length of the reads) of the input of a flucut run."""
  d = json.load(open(os.path.join(flucut_dir, "flucut_summary.json")))
  section = d.get("all") or d["groups"][0]
  lengths = section["read_lengths"]["input"]
  return section["reads"]["in"], lengths["median"]


def pairs_of(fastq):
  """(read pairs, length of the first read) of a FASTQ."""
  with gzip.open(fastq, "rt") as f:
    lines = sum(1 for _ in f)
  with gzip.open(fastq, "rt") as f:
    f.readline()
    first = f.readline().strip()
  return lines // 4, len(first)


def sample_row(root, row, factor, options, counted, subtypes):
  name = row["sample"]
  if counted:
    reads, length = reads_of(os.path.join(root, row["flucut_dir"]))
  else:
    reads, length = pairs_of(os.path.join(root, row["reads_1"]))
  ha, na = subtypes
  return {"sample": name, "genome": name, "subtype": ha + na,
          "factor": factor, "series": "no", "pairs": reads,
          "read_length": length, "reads_1": row["reads_1"],
          "reads_2": row.get("reads_2", ""), "flucut_options": options,
          "flucut_dir": "",
          "genome_path": "%s/%s.fasta" % (CONSENSUS_DIR,
                                          name.replace("/", "_")),
          "expected_subtype_ha": ha, "expected_subtype_na": na,
          "minor_genome": "", "minor_subtype": "", "minor_genome_path": "",
          "minor_fraction": ""}


def main(args):
  root = os.path.abspath(os.path.join(os.path.dirname(
      os.path.abspath(__file__)), args["--root"]))
  rows, missing = [], []
  for sheet, factor, options, counted in SHEETS:
    for row in read_sheet(os.path.join(root, sheet)):
      irma = os.path.join(root, row["irma_dir"])
      summary = os.path.join(root, row["flucut_dir"], "flucut_summary.json")
      if not os.path.isdir(os.path.join(irma, "tables")) or \
          (counted and not os.path.exists(summary)):
        missing.append(row["sample"])
        continue
      path = os.path.join(root, CONSENSUS_DIR,
                          row["sample"].replace("/", "_") + ".fasta")
      if write_consensus(irma, row["sample"], path) < len(SEGMENTS):
        missing.append(row["sample"] + " (fewer than 8 segments)")
      rows.append(sample_row(root, row, factor, options, counted,
                             irma_subtypes(irma)))
  with open(args["--out"], "w") as out:
    writer = csv.DictWriter(out, COLUMNS, delimiter="\t",
                            lineterminator="\n")
    writer.writeheader()
    writer.writerows(sorted(rows, key=lambda r: (r["factor"], r["sample"])))
  print("%d samples written" % len(rows), file=sys.stderr)
  for name in missing:
    print("left out or short: " + name, file=sys.stderr)


if __name__ == "__main__":
  main(docopt(__doc__))
