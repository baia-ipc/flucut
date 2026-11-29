"""The output of one IRMA run.

The coordinates of `tables/` and of the VCFs are those of the plain
consensus `<virus>_<gene>[_<subtype>].fasta`, 1-based. The amended
consensus `amended_consensus/<run>_<n>.fa` (n: the segment number) is
derived from it: N where too few reads support the base, IUPAC codes for
mixed positions, called indels applied.
"""

import csv
import glob
import os


def read_fasta(path):
  """The records of a FASTA file as (name, sequence) pairs."""
  records = []
  with open(path) as f:
    for line in f:
      line = line.strip()
      if line.startswith(">"):
        records.append([line[1:].split()[0], []])
      elif records:
        records[-1][1].append(line.upper())
  return [(n, "".join(s)) for n, s in records]


class IrmaRun:
  """One IRMA output directory."""

  def __init__(self, path):
    self.path = path.rstrip("/")

  def segment_name(self, gene):
    """The reference name of a gene in this run (e.g. A_HA_H5), or None
    where IRMA assembled no such segment."""
    files = sorted(glob.glob(f"{self.path}/*_{gene}*.fasta"))
    return os.path.basename(files[0])[:-len(".fasta")] if files else None

  def plain(self, gene):
    name = self.segment_name(gene)
    return read_fasta(f"{self.path}/{name}.fasta")[0][1] if name else None

  def amended(self, segment):
    files = glob.glob(f"{self.path}/amended_consensus/*_{segment}.fa")
    return read_fasta(files[0])[0][1] if files else None

  def _table(self, gene, kind):
    name = self.segment_name(gene)
    path = f"{self.path}/tables/{name}-{kind}.txt"
    if not name or not os.path.exists(path):
      return []
    with open(path) as f:
      return list(csv.DictReader(f, delimiter="\t"))

  def coverage(self, gene):
    """Position -> (depth, consensus base, consensus count, deletions,
    average quality of the consensus base)."""
    out = {}
    for r in self._table(gene, "coverage"):
      out[int(r["Position"])] = (
          int(r["Coverage Depth"]), r["Consensus"],
          int(r["Consensus_Count"]), int(r["Deletions"]),
          float(r["Consensus_Average_Quality"]))
    return out

  def variants(self, gene):
    """The variants IRMA called: position -> (minority allele,
    frequency)."""
    return {int(r["Position"]): (r["Minority_Allele"],
                                 float(r["Minority_Frequency"]))
            for r in self._table(gene, "variants")}

  def deletions(self, gene):
    """Called deletions: (upstream position, length, frequency)."""
    return [(int(r["Upstream_Position"]), int(r["Length"]),
             float(r["Frequency"]))
            for r in self._table(gene, "deletions") if r["Called"] == "TRUE"]

  def insertions(self, gene):
    """Called insertions: (upstream position, bases, frequency)."""
    return [(int(r["Upstream_Position"]), r["Insert"], float(r["Frequency"]))
            for r in self._table(gene, "insertions") if r["Called"] == "TRUE"]
