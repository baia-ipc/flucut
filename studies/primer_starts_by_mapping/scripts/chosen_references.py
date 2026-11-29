"""The references flucut chose for the first read file of a sample (one per
segment), from its JSON summary and the reference file it names, written
as FASTA with the gene as the name: ">PB2 PX491242.1".

Usage: python chosen_references.py <flucut_summary.json>
"""
import json
import sys

from Bio import SeqIO
from Bio.Seq import Seq
from Bio.SeqRecord import SeqRecord
from studylib.sequences import fasta_by_name


def main(path):
  d = json.load(open(path))
  group = sorted(d["groups"], key=lambda g: g["name"])[0]
  wanted = {x["reference"]: x["gene"] for x in group["sample"]["segments"]}
  seqs = fasta_by_name(d["references"]["file"], upper=False)
  SeqIO.write((SeqRecord(Seq(seqs[ref]), id=gene, description=f"{gene} {ref}")
               for ref, gene in sorted(wanted.items(), key=lambda x: x[1])),
              sys.stdout, "fasta-2line")


if __name__ == "__main__":
  if len(sys.argv) != 2:
    sys.exit(__doc__)
  main(sys.argv[1])
