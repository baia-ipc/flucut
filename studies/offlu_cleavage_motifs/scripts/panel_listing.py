#!/usr/bin/env python3
"""What the list of OFFLU says of the cleavage site of published H5 and
H7 haemagglutinin sequences.

For every record of the H5 and H7 panels the residues before the fusion
peptide are taken (the 20 residues before it, as flucut reads them from
reads) and looked up in the list as the program does: the longest listed
motif they end with.

Usage:
    panel_listing.py <cleavage_motifs.yaml> <panels dir> <out dir>

Writes <out dir>/panel_listing.tsv (one row per record) and
<out dir>/panel_listing_summary.tsv (records by panel and by what the
list says of their motif).
"""

import collections
import os
import re
import sys

from studylib.tables import write_tsv

CODONS = {}
BASES = "TCAG"
AMINO = "FFLLSSSSYY**CC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG"
for i, a in enumerate(AMINO):
  CODONS[BASES[i // 16] + BASES[(i // 4) % 4] + BASES[i % 4]] = a

FUSION = re.compile(r"G[A-Z]{2}GAIAG")
WIDE_AA = 20


def read_motifs(path: str) -> list[dict]:
  """The records of the metadata file."""
  rows, row = [], None
  for line in open(path):
    line = line.rstrip("\n")
    if not line.strip() or line.lstrip().startswith("#"):
      continue
    key, _, value = line.lstrip("- ").partition(": ")
    if line.startswith("- "):
      row = {key: value}
      rows.append(row)
    else:
      row[key] = value
  return rows


def translate(nt: str) -> str:
  nt = nt.upper()
  return "".join(CODONS.get(nt[i:i + 3], "X")
                 for i in range(0, len(nt) - 2, 3))


def fasta(path: str):
  name, seq = None, []
  for line in open(path):
    if line.startswith(">"):
      if name is not None:
        yield name, "".join(seq)
      name, seq = line[1:].strip(), []
    else:
      seq.append(line.strip())
  if name is not None:
    yield name, "".join(seq)


def find(motifs: list[dict], residues: str) -> tuple[str, dict | None]:
  """The status and the longest listed motif the residues end with."""
  best = [m for m in motifs if residues.endswith(m["motif"])]
  if not best:
    return "not_listed", None
  longest = max(len(m["motif"]) for m in best)
  best = [m for m in best if len(m["motif"]) == longest]
  low = any(m["phenotype"] != "HP" for m in best)
  high = any(m["phenotype"] != "LP" for m in best)
  status = ("listed_both" if low and high else
            "listed_high" if high else "listed_low")
  return status, best[0]


def main() -> None:
  motifs_path, panels, out = sys.argv[1:4]
  motifs = read_motifs(motifs_path)
  rows = []
  for panel in ("H5", "H7"):
    for name, seq in fasta(os.path.join(panels, panel + ".fasta")):
      # the reading frame is the one in which the fusion peptide is found
      protein, hits = "", []
      for frame in range(3):
        protein = translate(seq[frame:])
        hits = [m.start() for m in FUSION.finditer(protein)]
        if hits:
          break
      row = {"panel": panel, "record": name.split()[0],
             "description": name.split(" ", 1)[1] if " " in name else "",
             "fusion_peptides": len(hits), "residues": "",
             "status": "no_fusion_peptide", "listed_motif": "",
             "listed_table": "", "listed_source": ""}
      if len(hits) == 1 and hits[0] >= WIDE_AA:
        residues = protein[hits[0] - WIDE_AA:hits[0]]
        status, motif = find(motifs, residues)
        row.update(residues=residues, status=status)
        if motif:
          row.update(listed_motif=motif["motif"],
                     listed_table=motif["table"],
                     listed_source=motif["source"])
      rows.append(row)
  write_tsv(os.path.join(out, "panel_listing.tsv"), rows)
  count = collections.Counter((r["panel"], r["status"]) for r in rows)
  statuses = sorted({s for _, s in count})
  summary = [{"panel": p, "records": sum(count[(p, s)] for s in statuses),
              **{s: count[(p, s)] for s in statuses}}
             for p in ("H5", "H7")]
  write_tsv(os.path.join(out, "panel_listing_summary.tsv"), summary)
  for r in summary:
    print(r)


if __name__ == "__main__":
  main()
