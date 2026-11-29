"""Tests of the tables of the primer starts."""

import csv
import os
import sys

sys.path.insert(0, os.path.join(os.path.dirname(__file__), "..", "scripts"))
sys.path.insert(0, os.path.join(os.path.dirname(__file__), "..", "..",
                                "lib"))

import compare_sites  # noqa: E402
import primer_starts  # noqa: E402
import terminal_pairs  # noqa: E402

REPO = os.path.join(os.path.dirname(__file__), "..", "..", "..")


def test_other_pair_share(tmp_path):
  rows = [["run", "gene", "end", "class", "own_primer", "reads",
           "reads_mapped"],
          ["s", "HA", "left", "terminal", "yes", "30", "100"],
          ["s", "HA", "left", "terminal", "no", "10", "100"],
          ["s", "HA", "left", "internal", "no", "99", "100"]]
  with open(tmp_path / "primer_starts.tsv", "w") as f:
    csv.writer(f, delimiter="\t").writerows(rows)
  terminal_pairs.main(str(tmp_path))
  out = list(csv.DictReader(open(tmp_path / "terminal_pairs.tsv"),
                            delimiter="\t"))
  assert out == [{"run": "s", "gene": "HA", "end": "left", "reads": "40",
                  "own_pair": "30", "other_pair": "10",
                  "other_pair_share": "0.250"}]


def test_residue_changed_by_a_primer_base():
  ref = "GG" + "ATGAAATTTTAA"
  assert compare_sites.residues(ref, {6: "G"}) == "2K>E"
  assert compare_sites.residues(ref, {1: "C"}) == "UTR"


def test_influenza_b_primers_read():
  primers = primer_starts.read_primers(
    os.path.join(REPO, "metadata", "primers.yaml"))
  assert primers
  assert all(p["bases"].startswith("AG") for p in primers)
