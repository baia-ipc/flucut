"""Tests of the read classes, the codon in a consensus, the table and
the summary of the priming site codon."""

import os
import sys

sys.path.insert(0, os.path.join(os.path.dirname(__file__), "..", "scripts"))

import consensus_codon  # noqa: E402
import irma_subtype  # noqa: E402
import site_lib  # noqa: E402
import site_reads  # noqa: E402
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
  (tmp_path / "A_HA_H5.fasta").write_text(
      ">A_HA_H5\n" + "ATG" + LEFT + "ATA" + RIGHT + "\n")
  (tmp_path / "A_NA_N1.fasta").write_text(">A_NA_N1\nACGT\n")
  assert consensus_codon.find_codon(s, str(tmp_path)) == \
      ["A_HA_H5", "I", "ATA", "GGCGATAGCAGG", "protein motif"]
  assert irma_subtype.subtype(str(tmp_path)) == "H5N1"
  assert irma_subtype.subtype(str(tmp_path / "none")) == "-"


def sam(flag, pos, cigar, seq):
  return "\t".join(["r", str(flag), "ref", str(pos), "60", cigar, "*",
                    "0", "0", seq, "*"]) + "\n"


def test_read_classes():
  # codon at 0-based 100, site at 96, window 10, flank 30
  primed = sam(0, 97, "20M", "A" * 4 + "AAA" + "A" * 13)
  spanning = sam(0, 61, "80M", "C" * 40 + "ATA" + "C" * 37)
  reverse_primed = sam(16, 41, "66M", "G" * 66)   # 5' end at 105
  short = sam(0, 81, "30M", "T" * 30)             # neither
  deleted = sam(0, 61, "40M1D40M", "C" * 80)
  lines = ["@SQ\tSN:ref\tLN:300\n", primed, spanning, reverse_primed,
           short, deleted, sam(4, 0, "*", "*"), sam(256, 61, "80M", "C" * 80)]
  counts, starts, reflen, mapped = site_reads.count(lines, 100, 96, 10, 30)
  assert counts == {("primed", "AAA"): 1, ("spanning", "ATA"): 1,
                    ("primed", "GGG"): 1, ("spanning", "indel"): 1}
  assert reflen == 300 and mapped == 5
  assert starts == {96: 1, 60: 2, 105: 1, 80: 1}


def test_median_window():
  starts = {0: 3, 25: 1, 100: 7}
  assert site_reads.median_window(starts, 105, 21) == 1
  assert site_reads.median_window({}, 0, 21) == 0


def test_measures():
  untrimmed = {"primed": {"AAA": 9, "ATA": 1}, "spanning": {"ATA": 3},
               "background": {"site_window": 50, "median_window": 4}}
  trimmed = {"primed": {"AAA": 2}, "spanning": {},
             "background": {}}
  assert site_table.measures(untrimmed, trimmed, "AAA", None, "AAA",
                             "ATA") == \
      [10, 9, "90.0", 3, 3, "100.0", 2, 50, 4, "12.5", "AAA", "-"]
  none = {"primed": {}, "spanning": {}, "background": {}}
  assert site_table.measures(none, none, None, None, "AAA", "ATA")[2] == "-"


def test_consensus_moves():
  rows = [{"consensus_untrimmed": b, "consensus_trimmed": a}
          for b, a in (("AAA", "ATA"), ("ATA", "ATA"), ("ATA", "AAA"),
                       ("-", "ATA"))]
  assert site_summary.consensus_moves(rows, "AAA", "ATA") == [1, 1, 1, 1]
