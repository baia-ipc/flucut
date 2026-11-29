"""Tests of the sequence helpers of studylib."""

import gzip

import pytest
from Bio.Seq import reverse_complement

from studylib import sequences as sq

# the standard code written out by amino acid
BY_RESIDUE = {
  "F": "TTT TTC", "L": "TTA TTG CTT CTC CTA CTG",
  "S": "TCT TCC TCA TCG AGT AGC", "Y": "TAT TAC", "*": "TAA TAG TGA",
  "C": "TGT TGC", "W": "TGG", "P": "CCT CCC CCA CCG", "H": "CAT CAC",
  "Q": "CAA CAG", "R": "CGT CGC CGA CGG AGA AGG",
  "I": "ATT ATC ATA", "M": "ATG", "T": "ACT ACC ACA ACG", "N": "AAT AAC",
  "K": "AAA AAG", "V": "GTT GTC GTA GTG", "A": "GCT GCC GCA GCG",
  "D": "GAT GAC", "E": "GAA GAG", "G": "GGT GGC GGA GGG"}


def test_translate_all_codons():
  codons = {c: aa for aa, cs in BY_RESIDUE.items() for c in cs.split()}
  assert len(codons) == 64
  for codon, aa in codons.items():
    assert sq.translate_acgt(codon) == aa == sq.residue(codon)
    assert sq.translate_acgt(codon.lower()) == aa


def test_translate_conventions():
  # ambiguity codes and gaps read X, even where the residue is certain
  for codon in ("NNN", "GCN", "AAR", "AT-", "---"):
    assert sq.translate_acgt(codon) == "X"
  assert sq.residue("AT") == "X"
  assert sq.translate_acgt("ATGAAATAGG") == "MK*"     # last codon dropped
  assert sq.translate_acgt("ATGNNNTAA") == "MX*"
  assert sq.translate_acgt("AT") == ""


def test_longest_orf():
  assert sq.longest_orf("CCATGAAATAGCCATGAAAGGGTTTTAA") == (13, 28)
  assert sq.longest_orf("CCCCCC") == (0, 0)


def test_reverse_complement_reads_every_iupac_code():
  assert reverse_complement("AAGGN") == "NCCTT"
  assert reverse_complement("RYKMBDHVacgt") == "acgtBDHVKMRY"


def test_read_name():
  assert sq.read_name("r1 extra") == "r1"
  assert sq.read_name("r1\tfl:Z:x") == "r1"
  assert sq.read_name("r1") == "r1"


def test_fastq_pairs(tmp_path):
  text = "@r1 a\nACGT\n+\nIIII\n@r2\tfl:Z:x\nTT\n+\nII\n"
  plain = tmp_path / "r.fastq"
  plain.write_text(text)
  zipped = tmp_path / "r.fastq.gz"
  with gzip.open(zipped, "wt") as f:
    f.write(text)
  expected = [("r1 a", "ACGT"), ("r2\tfl:Z:x", "TT")]
  assert list(sq.fastq_pairs(str(plain))) == expected
  assert list(sq.fastq_pairs(str(zipped))) == expected


def test_fasta_checks(tmp_path):
  one = tmp_path / "one.fasta"
  one.write_text(">a x\nacg\nT\n\n")
  assert sq.one_sequence(str(one)) == "ACGT"
  assert sq.one_sequence(str(one), upper=False) == "acgT"
  assert sq.first_sequence(str(one)) == "ACGT"
  assert sq.fasta_by_name(str(one)) == {"a": "ACGT"}
  two = tmp_path / "two.fasta"
  two.write_text(">a\nAC\n>b\nGT\n")
  assert sq.fasta_by_name(str(two)) == {"a": "AC", "b": "GT"}
  with pytest.raises(ValueError):
    sq.one_sequence(str(two))
  dup = tmp_path / "dup.fasta"
  dup.write_text(">a\nAC\n>a\nGT\n")
  with pytest.raises(ValueError):
    sq.fasta_by_name(str(dup))
