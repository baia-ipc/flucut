"""Tests of the lookup of a motif in the list and of the genomes made
with a motif at the cleavage site."""

import os
import sys

HERE = os.path.dirname(__file__)
sys.path.insert(0, os.path.join(HERE, "..", "scripts"))

import make_site_genomes  # noqa: E402
import panel_listing  # noqa: E402

MOTIFS = os.path.join(HERE, "..", "..", "..", "metadata",
                      "cleavage_motifs.yaml")

# a haemagglutinin of 24 codons: a head, the site, the fusion peptide
HEAD = "ATGAAAGCAAACCTACTAGTACTA"
PEPTIDE = "GGACTATTTGGAGCAATAGCAGGA"


def motifs():
  return panel_listing.read_motifs(MOTIFS)


def test_the_table_is_read():
  rows = motifs()
  assert len(rows) == 125
  assert {r["phenotype"] for r in rows} == {"LP", "HP", "LP/HP"}


def test_a_listed_low_pathogenic_motif():
  status, row = panel_listing.find(motifs(), "KSTRLVLATGLRNSPQRETR")
  assert status == "listed_low"
  assert row["motif"] == "PQRETR"


def test_the_longest_motif_is_the_one_found():
  status, row = panel_listing.find(motifs(), "GLRNSPQREERRKKR")
  assert status == "listed_high"
  assert row["motif"] == "PQREERRKKR"


def test_a_motif_not_in_the_list():
  status, row = panel_listing.find(motifs(), "KSTRLVLATGLRNSPQRKRKR")
  assert status == "not_listed"
  assert row is None


def test_translate_and_the_fusion_peptide():
  protein = panel_listing.translate(HEAD + PEPTIDE)
  assert protein == "MKANLLVLGLFGAIAG"
  assert panel_listing.FUSION.search(protein).start() == 8


def test_a_site_is_encoded_and_read_back():
  residues = "PQRERRRKR"
  seq = HEAD + make_site_genomes.encode(residues) + PEPTIDE
  frame, at, protein = make_site_genomes.site_of(seq)
  assert frame == 0
  assert protein[at - len(residues):at] == residues
