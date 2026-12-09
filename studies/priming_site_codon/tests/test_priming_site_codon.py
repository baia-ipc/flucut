"""Tests of the read classes, the codon in a consensus, the table and
the summary of the priming site codon."""

import collections
import os
import sys

sys.path.insert(0, os.path.join(os.path.dirname(__file__), "..", "scripts"))

import consensus_codon  # noqa: E402
import irma_subtype  # noqa: E402
import site_lib  # noqa: E402
import site_summary  # noqa: E402
import site_table  # noqa: E402

# a reference in frame: 5 residues, the site's codon (AAA, K), 2 more,
# then the template the anchor is taken from
LEFT = "GGTCTGTTTGGGGCG"          # G L F G A
CODON = "AAA"
RIGHT = "GCAGGGTTTATAGAGGGAGGATGG"
REFERENCE = "ATG" + LEFT + CODON + RIGHT
DEFINITION = {"codon_start": len("ATG" + LEFT) + 1,
              "site_start": len("ATG" + LEFT) - 3, "site_length": 12,
              "primer_codon": "AAA", "template_codon": "ATA",
              "segment": "HA"}


def site():
  return site_lib.PrimingSite(("ref", REFERENCE), DEFINITION, 5, 2, 5, 14)


def test_site_from_reference():
  s = site()
  assert s.codon == 18 and s.site == 14
  assert s.motif.pattern == "GLFGA(.)AG"
  assert s.bridge == "GCAGG" and s.anchor == "GTTTATAGAGGGAG"
  assert s.masked() == "ATG" + LEFT + "NNN" + RIGHT


def test_codon_by_motif_and_by_anchor():
  s = site()
  template = "CC" + "ATG" + LEFT + "ATA" + RIGHT
  assert s.by_motif(template) == ("I", "ATA", "GGCGATAGCAGG")
  # two bases of primer more: the frame shifts at the site, the motif
  # is lost and the downstream template finds the codon
  shifted = "ATG" + LEFT[:-3] + "AGCGA" + "AAA" + RIGHT
  assert s.by_motif(shifted) is None
  assert s.by_anchor(shifted) == ("K", "AAA", "GCGAAAAGCAGG")
  # the bases between the codon and the anchor differ: no codon
  assert s.by_anchor("ATG" + LEFT + "AAA" + "GCTGG" + RIGHT[5:]) is None


def test_find_codon(tmp_path):
  s = site()
  assert consensus_codon.find_codon(s, str(tmp_path / "none"))[0] == \
      "no assembly"
  assert consensus_codon.find_codon(s, str(tmp_path))[0] == \
      "no HA consensus"
  amended = tmp_path / "amended_consensus"
  amended.mkdir()
  (amended / "run_4.fa").write_text(
      ">run_4\n" + "ATG" + LEFT + "AWA" + RIGHT + "\n")
  (amended / "run_6.fa").write_text(">run_6\nACGT\n")
  assert consensus_codon.find_codon(s, str(tmp_path)) == \
      ["run_4", "X", "AWA", "GGCGAWAGCAGG", "protein motif"]
  # the subtype is read from the names of the plain consensus files
  (tmp_path / "A_HA_H5.fasta").write_text(">A_HA_H5\nACGT\n")
  (tmp_path / "A_NA_N1.fasta").write_text(">A_NA_N1\nACGT\n")
  assert irma_subtype.subtype(str(tmp_path)) == "H5N1"
  assert irma_subtype.subtype(str(tmp_path / "none")) == "-"


def test_measures():
  untrimmed = {"primed": {"AAA": 9, "ATA": 1}, "spanning": {"ATA": 3},
               "fragment_start": {"ATA": 4}, "primed_unreached": {"AAA": 6},
               "primed_mixed": {},
               "background": {"site_window": 50, "median_window": 4}}
  trimmed = {"primed": {"AAA": 2}, "spanning": {},
             "background": {}}
  assert site_table.measures(untrimmed, trimmed, "AAA", None, "ATA", "AAA",
                             "ATA") == \
      [10, 9, "90.0", 4, 6, 0, 3, 3, "100.0", 2, 50, 4, "12.5", "AAA", "-",
       "ATA", "no call", "fixed"]
  none = collections.defaultdict(dict)
  assert site_table.measures(none, none, None, None, None, "AAA",
                             "ATA")[2] == "-"


def test_effect_of_removing_the_internal_primers():
  effect = site_table.effect
  assert effect("AAA", "ATA", "AAA", "ATA") == "fixed"
  assert effect("AWA", "ATA", "AAA", "ATA") == "fixed"
  assert effect("AAA", "AWA", "AAA", "ATA") == "changed otherwise"
  assert effect("ATA", "ATA", "AAA", "ATA") == "unchanged"
  assert effect("AAA", "-", "AAA", "ATA") == "no call"
  assert effect("-", "-", "AAA", "ATA") == "no codon"
  assert effect("AAA", "NNA", "AAA", "ATA") == "no call"


def test_consensus_moves():
  rows = [{"consensus_untrimmed": b, "consensus_trimmed": a}
          for b, a in (("AAA", "ATA"), ("ATA", "ATA"), ("ATA", "AAA"),
                       ("-", "ATA"))]
  assert site_summary.consensus_moves(rows, "AAA", "ATA") == [1, 1, 1, 1]
