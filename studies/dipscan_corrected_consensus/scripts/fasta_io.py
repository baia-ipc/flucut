"""Consensus FASTA files: one record per segment, named
"<sample> <reference record name>", in the order of the reference genome
(the form DIPScan reads). The reference record names end in the gene
(H3N2_seg3_PA)."""


def read_fasta(path):
  """[(name, sequence upper case)] of a FASTA file; the name is the
  whole header line after '>'."""
  records = []
  with open(path) as f:
    for line in f:
      line = line.strip()
      if line.startswith(">"):
        records.append([line[1:], []])
      elif line and records:
        records[-1][1].append(line)
  return [(name, "".join(parts).upper()) for name, parts in records]


def write_fasta(records, handle):
  for name, seq in records:
    handle.write(f">{name}\n{seq}\n")


def gene(name):
  """The gene at the end of a record name (H3N2_seg3_PA -> PA)."""
  return name.split()[-1].rsplit("_", 1)[-1]


def by_gene(records):
  """gene -> sequence of the records of a consensus FASTA."""
  return {gene(name): seq for name, seq in records}
