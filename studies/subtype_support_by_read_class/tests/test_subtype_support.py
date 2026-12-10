"""Tests of the panel, the best match, the coverage and the reading of
the cleavage site."""

import os
import sys

sys.path.insert(0, os.path.join(os.path.dirname(__file__), "..", "scripts"))

import best_match  # noqa: E402
import read_sites  # noqa: E402
import split_panel  # noqa: E402
import subtype_support  # noqa: E402
from Bio.Seq import reverse_complement  # noqa: E402


def test_gene_and_subtype():
  g = split_panel.gene_and_subtype
  assert g("PV1 Influenza A virus (A/goose/Chile/1/2023(H5N1)) segment 4 "
           "hemagglutinin (HA) gene") == ("4", "HA", "H5")
  assert g("X Influenza A virus (A/x/2016(H9N2)) segment 6") == \
      ("6", "NA", "N2")
  assert g("Y Influenza A virus (A/x/2016(H9N2)) segment 7") == \
      ("7", "internal", "")
  assert g("no segment here") == ("", "", "")


def paf(read, ref, score, matches, columns, length=100):
  return "\t".join([read, str(length), "0", "90", "+", ref, "1000", "10",
                    "100", str(matches), str(columns), "60",
                    "AS:i:%d" % score])


def test_best_alignment(tmp_path):
  path = tmp_path / "a.paf"
  path.write_text("\n".join([paf("r1", "A", 50, 80, 90),
                             paf("r1", "B", 70, 85, 90),
                             paf("r2", "A", 40, 30, 40),
                             paf("r2", "B", 40, 60, 80)]) + "\n")
  best = best_match.best(str(path))
  assert best["r1"][5] == "B"
  assert best["r2"][5] == "B"     # a tie goes to the longer alignment


def test_covered():
  matches = {"r%d" % i: ("A", 0.9, 1.0, 0, 50, 100) for i in range(10)}
  matches["x"] = ("B", 0.9, 1.0, 0, 100, 100)
  assert subtype_support.covered(matches, "A") == (0.5, 100)
  assert subtype_support.covered(matches, "C") == (0.0, 0)


def test_site_of():
  # PEQRERRRKRGLFGAIAG, in codons, then the reverse complement
  codons = {"P": "CCA", "E": "GAA", "Q": "CAA", "R": "AGA", "K": "AAA",
            "G": "GGA", "L": "CTA", "F": "TTT", "A": "GCA", "I": "ATA"}
  seq = "T" + "".join(codons[a] for a in "PEQRERRRKRGLFGAIAG")
  assert read_sites.site_of(seq, "GLFGAIAG") == "QRERRRKR"
  other = reverse_complement(seq)
  assert read_sites.site_of(other, "GLFGAIAG") == "QRERRRKR"
  assert read_sites.site_of(seq[:40], "GLFGAIAG") is None


def test_class_of_a_stored_table_has_its_present_name(tmp_path):
  import tables
  sample = tmp_path / "s"
  sample.mkdir()
  (sample / "full.best.tsv").write_text(
    "gene\tsubtype\tidentity\tread_share\nHA\tH3\t0.9\t1.0\n")
  rows = list(tables.best_match_rows(str(tmp_path), "s"))
  assert rows[0][:4] == ["s", "terminal_5p", "HA", "H3"]
