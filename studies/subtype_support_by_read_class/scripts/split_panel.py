# (c) 2026 Giorgio Gonnella
"""Split a reference panel into one FASTA per HA and NA subtype.

The segment and the subtype of each record are read from its GenBank
title ("segment 4 ... (A/.../2023(H5N1))" gives segment 4, subtype H5).
Records of the internal segments are written to internal.fasta.

Usage:
  split_panel.py <panel.fasta> <outdir>

Writes <outdir>/<subtype>.fasta (H5.fasta, N1.fasta, ...) and
<outdir>/records.tsv (accession, segment, gene, subtype, length, title).
"""

import os
import re
import sys

from Bio import SeqIO
from Bio.Seq import Seq
from Bio.SeqRecord import SeqRecord

GENES = {"4": "HA", "6": "NA"}


def gene_and_subtype(title):
  """The gene (HA, NA or an internal one) and the subtype of a record."""
  segment = re.search(r"segment (\d)", title)
  subtypes = re.findall(r"\((H\d+)(N\d+)\)", title)
  if not segment:
    return "", "", ""
  number = segment.group(1)
  gene = GENES.get(number, "internal")
  if gene == "internal" or not subtypes:
    return number, gene, ""
  h, n = subtypes[-1]
  return number, gene, h if number == "4" else n


def main(panel, outdir):
  os.makedirs(outdir, exist_ok=True)
  rows, groups = [], {}
  for record in SeqIO.parse(panel, "fasta"):
    name, title, seq = record.id, record.description, str(record.seq)
    number, gene, subtype = gene_and_subtype(title)
    rows.append((name, number, gene, subtype, str(len(seq)), title))
    groups.setdefault(subtype or "internal", []).append(
        SeqRecord(Seq(seq), id=name, description=title))
  for subtype, group in groups.items():
    with open(os.path.join(outdir, subtype + ".fasta"), "w") as out:
      SeqIO.write(group, out, "fasta-2line")
  with open(os.path.join(outdir, "records.tsv"), "w") as out:
    out.write("accession\tsegment\tgene\tsubtype\tlength\ttitle\n")
    for row in sorted(rows, key=lambda r: (r[1], r[3], r[0])):
      out.write("\t".join(row) + "\n")
  print("%d records, %d groups" % (len(rows), len(groups)))


if __name__ == "__main__":
  if len(sys.argv) != 3:
    sys.exit(__doc__)
  main(sys.argv[1], sys.argv[2])
