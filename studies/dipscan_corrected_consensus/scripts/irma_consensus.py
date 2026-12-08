#!/usr/bin/env python3
"""The consensus of an IRMA run as a FASTA file for DIPScan and scoring.

Usage:
  irma_consensus.py <irma-dir> <subtype> <reference.fasta> <sample>

Writes on the standard output one record per record of the reference
genome, in its order, named "<sample> <reference record name>", with the
amended consensus of IRMA for the gene of the record. A segment IRMA did
not assemble is a single N.
"""

import glob
import sys

from fasta_io import gene, read_fasta, write_fasta

GENES = ["PB2", "PB1", "PA", "HA", "NP", "NA", "MP", "NS"]
# IRMA numbers the segments of influenza B with PB1 before PB2
GENES_B = ["PB1", "PB2", "PA", "HA", "NP", "NA", "MP", "NS"]


def irma_number(gene_name, subtype):
  """The number IRMA gives a segment in its file names."""
  return (GENES_B if subtype.startswith("B") else GENES).index(
      gene_name) + 1


def amended(irma_dir, gene_name, subtype):
  """The amended consensus of a gene (upper case), or None."""
  n = irma_number(gene_name, subtype)
  files = glob.glob(f"{irma_dir}/amended_consensus/*_{n}.fa")
  if not files:
    return None
  records = read_fasta(files[0])
  return records[0][1] if records else None


def consensus_records(irma_dir, subtype, reference, sample):
  out = []
  for name, _ in read_fasta(reference):
    seq = amended(irma_dir, gene(name), subtype)
    out.append((f"{sample} {name}", seq or "N"))
  return out


def main():
  if len(sys.argv) != 5:
    sys.exit(__doc__)
  irma_dir, subtype, reference, sample = sys.argv[1:]
  write_fasta(consensus_records(irma_dir, subtype, reference, sample),
              sys.stdout)


if __name__ == "__main__":
  main()
