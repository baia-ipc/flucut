#!/usr/bin/env python3
"""The records the reads of each run are mapped to, and the references
of flucut's runs.

Records: for each run of ../samples.tsv, the consensus of its IRMA run on
the untrimmed reads (`untrimmed_irma_dir`: `<virus>_<gene>[_<subtype>].fasta`,
before IRMA masks the bases of low support), one FASTA file with one record
per segment, titled `<run>_seg<n> segment <n>` (n: the segment number, 1 to
8), written to the column `isolate_path`. The amended consensus is not
used: in 82 of the 656 segments of these runs it is masked to N for most of
its length.

References: the union of the built-in reference sets the flucut runs
used (v3-v1 and v5-v1), written to the file given with --references, so
that the sites flucut reports (named by their reference) can be located
in the records.

Usage: python3 make_records.py <samples.tsv> --v3 <fasta> --v5 <fasta>
           --references <union.fasta>
Run from the root of the data tree.
"""

import argparse
import csv
import glob
import os

from Bio import SeqIO


# the segment number of each gene in IRMA's names, for influenza A and B
NUMBER = {"A": {g: n for n, g in enumerate(
              ["PB2", "PB1", "PA", "HA", "NP", "NA", "MP", "NS"], 1)},
          "B": {g: n for n, g in enumerate(
              ["PB1", "PB2", "PA", "HA", "NP", "NA", "MP", "NS"], 1)}}


def records(run, irma):
  out = []
  for path in glob.glob(f"{irma}/[AB]_*.fasta"):
    virus, gene = os.path.basename(path)[:-len(".fasta")].split("_")[:2]
    n = NUMBER[virus][gene]
    rec = next(SeqIO.parse(path, "fasta"))
    rec.id, rec.description = f"{run}_seg{n}", f"segment {n}"
    out.append((n, rec))
  return [r for _, r in sorted(out)]


def union(paths, out):
  seen = {}
  for path in paths:
    for r in SeqIO.parse(path, "fasta"):
      if r.id in seen and str(seen[r.id].seq) != str(r.seq):
        raise SystemExit(f"{r.id} differs between the sets")
      seen.setdefault(r.id, r)
  SeqIO.write(seen.values(), out, "fasta")
  return len(seen)


def main():
  ap = argparse.ArgumentParser()
  ap.add_argument("samples")
  ap.add_argument("--v3", required=True)
  ap.add_argument("--v5", required=True)
  ap.add_argument("--references", required=True)
  a = ap.parse_args()
  with open(a.samples, newline="") as f:
    for row in csv.DictReader(f, delimiter="\t"):
      os.makedirs(os.path.dirname(row["isolate_path"]), exist_ok=True)
      SeqIO.write(records(row["sample"], row["untrimmed_irma_dir"]),
                  row["isolate_path"], "fasta")
  print(f"{union([a.v3, a.v5], a.references)} reference sequences")


if __name__ == "__main__":
  main()
