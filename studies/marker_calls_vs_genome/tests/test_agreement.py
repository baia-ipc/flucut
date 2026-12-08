"""Tests of the agreement table of a consensus genome with flucut and of
the note on what the genome has at a site."""

import os
import sys

sys.path.insert(0, os.path.join(os.path.dirname(__file__), "..", "scripts"))

import agreement  # noqa: E402
import site_note  # noqa: E402
from genome_truth import CODONS  # noqa: E402

PB2_SITE = {"anchor": "QSRMQFSS", "kind": "residues", "offset": -3,
            "window": 3, "segment": 1}


def encode(protein):
  """A DNA sequence for the residues (the first codon of each)."""
  first = {}
  for codon, aa in CODONS.items():
    first.setdefault(aa, codon)
  return "".join(first[a] for a in protein)


def test_agreement_kinds():
  assert agreement.kind({"expected": "E", "called": "E"}) == "agree"
  assert agreement.kind({"expected": "E", "called": "K"}) == "differ"
  assert agreement.kind({"expected": "E", "called": ""}) == "genome_only"
  assert agreement.kind(
      {"expected": "not placeable", "called": "K"}) == "flucut_only"
  assert agreement.kind(
      {"expected": "not placeable", "called": ""}) == "neither"


def test_agreement_counts_by_group_and_marker():
  rows = [{"factor": "a", "marker": "M", "expected": "E", "called": "E"},
          {"factor": "a", "marker": "M", "expected": "E", "called": ""},
          {"factor": "b", "marker": "M", "expected": "E", "called": "K"}]
  counts = {(g, m): c for g, m, c in agreement.count(rows)}
  assert counts[("a", "M")]["agree"] == 1
  assert counts[("a", "M")]["genome_only"] == 1
  assert counts[("b", "M")]["differ"] == 1


def test_clean_site_has_nothing_to_note():
  seq = "ATG" + encode("EQSRMQFSS")
  assert site_note.describe(seq, PB2_SITE) == \
      "no ambiguity code, no stop codon in frame"


def test_ambiguity_code_in_the_anchor_is_noted():
  seq = "ATG" + encode("EQSRMQFSS")
  seq = seq[:10] + "N" + seq[11:]          # a base of the second residue
  assert "ambiguity code N" in site_note.describe(seq, PB2_SITE)


def test_absent_anchor_gives_the_closest_match():
  seq = "ATG" + encode("EQSKLQFSS")
  note = site_note.describe(seq, PB2_SITE)
  assert "closest match differs in 2 residues" in note
