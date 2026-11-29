"""Tests of the genetic code and the main reading frame."""

from studylib import orf

STANDARD = {"TTT": "F", "TTA": "L", "TCT": "S", "TAT": "Y", "TAA": "*",
            "TGA": "*", "TGG": "W", "CTT": "L", "CCT": "P", "CAT": "H",
            "CAA": "Q", "CGT": "R", "ATT": "I", "ATG": "M", "ACT": "T",
            "AAT": "N", "AAA": "K", "AGT": "S", "AGA": "R", "AGG": "R",
            "GTT": "V", "GCT": "A", "GAT": "D", "GAA": "E", "GGT": "G",
            "GGG": "G"}


def test_genetic_code():
  assert len(orf.CODE) == 64
  for codon, residue in STANDARD.items():
    assert orf.translate(codon) == residue
  assert orf.translate("NNN") == "X"


def test_longest_orf():
  seq = "CCATGAAATAGCCATGAAAGGGTTTTAA"
  assert orf.longest_orf(seq) == (13, 28)
