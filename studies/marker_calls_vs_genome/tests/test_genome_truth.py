"""Tests of the reader of the markers of a genome."""

import os
import sys

sys.path.insert(0, os.path.join(os.path.dirname(__file__), "..", "scripts"))

import genome_truth as g  # noqa: E402

# a codon for each residue used in the fixtures
C = {"K": "AAA", "E": "GAA", "Q": "CAA", "S": "TCT", "M": "ATG", "T": "ACT",
     "R": "CGT", "F": "TTT", "G": "GGT", "A": "GCT", "I": "ATT", "L": "CTT",
     "D": "GAT", "N": "AAT", "Y": "TAT", "H": "CAT", "P": "CCT", "V": "GTT",
     "C": "TGT", "W": "TGG", "*": "TAA"}


def dna(protein):
  return "".join(C[a] for a in protein)


RESIDUES = {"marker": "T-1", "segment": 1, "kind": "residues",
            "anchor": "QSRMQFSS", "offset": -3, "window": 3}


def test_translate():
  assert g.translate("ATGAAAGGGTAA") == "MKG*"
  assert g.translate("ATGNAA") == "MX"
  assert g.translate("ATGAA") == "M"


def test_residues_before_the_anchor():
  seq = "GG" + dna("MMMEQSRMQFSSAAA")
  assert g.marker_value(seq, RESIDUES) == ("E", "exact", "")


def test_the_anchor_in_another_frame():
  seq = dna("MMMKQSRMQFSSAAA")
  shifted = "CC" + seq
  assert g.marker_value(shifted, RESIDUES) == ("K", "exact", "")


def test_one_residue_may_differ():
  seq = dna("MMMEQSRMQFSTAAA")
  value, placement, _ = g.marker_value(seq, RESIDUES)
  assert (value, placement) == ("E", "approximate 1")


def test_two_residues_differing_are_not_placeable():
  seq = dna("MMMEQSRMQFTTAAA")
  value, placement, note = g.marker_value(seq, RESIDUES)
  assert value is None and placement == "none"
  assert note == "the anchor is absent"


def test_an_anchor_found_twice_is_not_placeable():
  seq = dna("MEQSRMQFSSMMKQSRMQFSSAAA")
  assert g.marker_value(seq, RESIDUES)[0] is None


def test_class_and_wildcard_in_an_anchor():
  marker = dict(RESIDUES, anchor="C[AS]N.T", window=3, offset=-3)
  seq = dna("MMMDCSNQTAAA")
  assert g.marker_value(seq, marker)[0] == "D"


def test_to_stop_keeps_the_last_four_residues_and_the_stop():
  marker = {"marker": "T-2", "segment": 8, "kind": "to_stop",
            "anchor": "DGRPPLPP", "offset": 0, "window": 48}
  seq = dna("MDGRPPLPPKKRSEV*MM")
  assert g.marker_value(seq, marker)[0] == "RSEV*"
  short = dna("MDGRPPLPPK*MM")
  assert g.marker_value(short, marker)[0] == "K*"
  none = dna("MDGRPPLPP" + "K" * 20 + "*")
  assert g.marker_value(none, marker)[0] is None


def test_frame_length_counts_the_codons_before_the_stop():
  marker = {"marker": "T-3", "segment": 2, "kind": "frame_length",
            "anchor": "YTGDPPYS", "offset": 1, "window": 276}
  seq = dna("MYTGDPPYS") + "A" + dna("KKKKK*")
  assert g.marker_value(seq, marker)[0] == "5"


def test_span_is_the_distance_between_the_anchors():
  marker = {"marker": "T-4", "segment": 6, "kind": "span",
            "anchor": "MNPNQ", "anchor2": "HANDT", "offset": 0, "window": 0}
  seq = dna("MNPNQ" + "A" * 10 + "HANDT")
  assert g.marker_value(seq, marker)[0] == "45"


def test_cleavage_site_is_the_eight_residues_before_the_fusion_peptide():
  site = {"fusion_peptide": "G..GAIAG", "site_nt": 24}
  seq = dna("MKNVPSIQSRGLFGAIAGFLE")
  assert g.cleavage_value(seq, site) == ("NVPSIQSR", "exact", "")
  assert g.cleavage_value(dna("MKKK"), site)[0] is None


def test_segments_are_found_by_the_header_or_the_order(tmp_path):
  fasta = tmp_path / "g.fasta"
  fasta.write_text(">a segment 2\nAAA\n>b segment 1\nCCC\n")
  found = g.segment_sequences(g.read_fasta(str(fasta)))
  assert found == {2: "AAA", 1: "CCC"}


def test_an_influenza_b_genome_has_no_marker_of_influenza_a(tmp_path):
  fasta = tmp_path / "b.fasta"
  protein = "MKKLVLATGLRNSPNVPSIQSRGLFGAIAGFLE"
  fasta.write_text(">x segment 4\n" + dna(protein) + "\n")
  markers, site = g.load_definitions(
      os.path.join(os.path.dirname(__file__), "..", "..", "..", "metadata",
                   "markers.yaml"))
  rows = g.genome_rows("s", str(fasta), markers, site, "B")
  assert {r[2] for r in rows[:-1]} == {g.NOT_PLACEABLE}
  assert rows[-1][1:3] == ["cleavage-site", "KLVLATGLRNSPNVPSIQSR"]


def test_position_of_a_residue_marker():
  import marker_positions as m
  seq = "GG" + dna("MMMEQSRMQFSSAAA")
  # the window is the codon before the anchor: bases 12 to 14 (from 1)
  assert m.marker_span(seq, RESIDUES) == (12, 14)
  assert m.marker_span(dna("MMMAAA"), RESIDUES) is None


def test_a_value_with_an_ambiguity_code_is_not_placeable():
  seq = "GG" + dna("MMMEQSRMQFSSAAA")
  assert g.determinate("E", "") == ("E", "")
  assert g.determinate("EX", "") == (None, "ambiguity code in the sequence")
  assert g.determinate(None, "absent") == (None, "absent")


def test_an_ambiguity_code_before_the_stop_leaves_the_length_open():
  window = {"window": 30}
  seq = dna("MKQ") + "TRG" + dna("AA*")
  assert g.value_frame_length(seq, window, 0) == (None,
      "ambiguity code before the stop codon")
  assert g.value_frame_length(dna("MKQAA*"), window, 0) == ("5", "")
  assert g.value_to_stop(dna("MKQAA*"), window, 0) == ("KQAA*", "")
