# (c) 2026 Giorgio Gonnella
"""Reading FASTA files, with Biopython."""

import re

from Bio import SeqIO


def read_fasta(path):
  """The records of a FASTA file as (name, upper-case sequence, header)
  tuples: the name is the first word of the header line."""
  return [(r.id, str(r.seq).upper(), r.description)
          for r in SeqIO.parse(path, "fasta")]


def segment_number(header):
  """The segment number of a record ("segment 4" in its header), or None."""
  m = re.search(r"segment (\d)", header)
  return int(m.group(1)) if m else None
