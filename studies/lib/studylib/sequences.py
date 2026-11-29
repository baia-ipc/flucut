"""The few conventions of the evaluations for sequence files and
translation that Biopython does not give: a file with exactly one
sequence, FASTA by name without duplicates, FASTQ as (title, bases)
pairs, read names, and translation with the codons that are not three
of A, C, G, T read as X."""

import gzip
import re

from Bio import SeqIO
from Bio.Data.CodonTable import standard_dna_table
from Bio.Seq import translate
from Bio.SeqIO.QualityIO import FastqGeneralIterator

STOPS = set(standard_dna_table.stop_codons)
_NOT_BASES = re.compile(r"[^ACGT]")


def read_name(title: str) -> str:
  """The name of a read: the first word of its title."""
  return title.split(None, 1)[0] if title.strip() else ""


def fastq_pairs(path: str):
  """(title without '@', bases) of each record of a FASTQ file, gzipped
  or not."""
  opener = gzip.open if str(path).endswith(".gz") else open
  with opener(path, "rt") as handle:
    for title, seq, _ in FastqGeneralIterator(handle):
      yield title, seq


def first_sequence(path: str, upper: bool = True) -> str:
  """The bases of the first record of a FASTA file."""
  seq = str(next(SeqIO.parse(path, "fasta")).seq)
  return seq.upper() if upper else seq


def one_sequence(path: str, upper: bool = True) -> str:
  """The bases of a FASTA file of exactly one record."""
  records = list(SeqIO.parse(path, "fasta"))
  if len(records) != 1:
    raise ValueError(f"{path}: {len(records)} records, one expected")
  seq = str(records[0].seq)
  return seq.upper() if upper else seq


def fasta_by_name(path: str, upper: bool = True) -> dict[str, str]:
  """{first word of the header: bases}; a name given twice is an error."""
  out: dict[str, str] = {}
  for record in SeqIO.parse(path, "fasta"):
    if record.id in out:
      raise ValueError(f"{path}: two records named {record.id}")
    seq = str(record.seq)
    out[record.id] = seq.upper() if upper else seq
  return out


def translate_acgt(seq: str) -> str:
  """The residues of the whole codons of <seq> from its first base (an
  incomplete last codon is left out), in either case. Biopython reads
  an ambiguity code that does not change the residue (GCN is A) and
  rejects a gap; here a codon with any character other than A, C, G, T
  is X, and a stop is *."""
  seq = seq[:len(seq) // 3 * 3].upper()
  codons = (seq[i:i + 3] for i in range(0, len(seq), 3))
  return translate("".join("NNN" if _NOT_BASES.search(c) else c
                           for c in codons))


def residue(codon: str) -> str:
  """The residue of one codon (X: not three of A, C, G, T)."""
  return translate_acgt(codon) if len(codon) == 3 else "X"


def longest_orf(seq: str) -> tuple[int, int]:
  """(start, end) of the longest ATG-to-stop frame of <seq>, 0-based,
  end exclusive (the stop included); (0, 0) if there is none."""
  best = (0, 0)
  for frame in range(3):
    start = None
    for i in range(frame, len(seq) - 2, 3):
      codon = seq[i:i + 3]
      if start is None and codon == "ATG":
        start = i
      elif start is not None and codon in STOPS:
        if i + 3 - start > best[1] - best[0]:
          best = (start, i + 3)
        start = None
  return best
