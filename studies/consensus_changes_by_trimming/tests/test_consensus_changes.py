"""Tests of the alignments, read classes and tags of the consensus
changes by trimming."""

import os
import sys

sys.path.insert(0, os.path.join(os.path.dirname(__file__), "..", "scripts"))

import consensus_differences as cd  # noqa: E402
import flucut_site_reads  # noqa: E402
import other_isolates  # noqa: E402
import site_primer_similarity as sps  # noqa: E402
import summary_by_position  # noqa: E402
import trimmed_runs as tr  # noqa: E402

PRIMER = {"uni12A": "AGCAAAAGCAGG", "uni12G": "AGCGAAAGCAGG"}


def test_differences():
  ref = "ATGAAACCCGGGTTT"
  assert cd.differences(ref, ref) == []
  assert cd.differences("ATGAAACCAGGGTTT", ref) == [(9, "sub", "C", "A")]
  # a base missing from a run of three C (positions 7 to 9): the gap is
  # placed at the start of the run, as variants are normalised
  assert cd.differences("ATGAAACCGGGTTT", ref) == [(7, "del", "C", "-")]


def test_residue():
  assert cd.residue("ATGAAACCC", 4) == (2, 2)
  assert cd.residue("ATGAAACC", 4) is None
  assert cd.residue("CTGAAACCC", 4) is None


def test_collinear():
  assert cd.collinear("ATGAAACCC", "ATGAAACCC")
  assert cd.collinear("ATGAATCCC", "ATGAAACCC")
  assert not cd.collinear("ATGAACCC", "ATGAAACCC")


def test_trimmed_position():
  untr = "ACGTACGTAC"
  assert sps.trimmed_position(untr, untr, 4) == 4
  # one base missing before position 4: it moves one to the left
  assert sps.trimmed_position(untr, "ACTACGTAC", 4) == 3


def test_best_match_and_primer_base():
  region = "TTTTTTTTTT" + PRIMER["uni12A"] + "CCCCCCCCCC"
  errors, form, index = sps.best_match(region, 12, PRIMER)
  assert (errors, form, index) == (0, "uni12A", 3)
  assert sps.is_primer("C", 3, PRIMER) == "yes"
  # the two forms differ at their fourth base: either base counts
  assert sps.is_primer("A", 4, PRIMER) == "both"
  assert sps.is_primer("A", None, PRIMER) == "NA"


def test_read_class():
  inside = {"ol": "internal", "ml": ("R1", 120)}
  assert flucut_site_reads.read_class(inside, "R1", 105, 18) == \
      "internal_covering"
  assert flucut_site_reads.read_class(inside, "R1", 120, 18) == \
      "internal_template"
  assert flucut_site_reads.read_class({"ol": "terminal"}, "R1", 5, 18) == \
      "terminal"
  assert flucut_site_reads.read_class({}, "R1", 5, 18) == "unknown"


def test_base_in():
  assert other_isolates.base_in("GGACGTTAC", "ACGTAC", 4) == "T"


def test_tags():
  t = tr.parse_tags(["fs:Z:+", "fl:Z:uni12r", "ol:Z:internal",
                     "ml:Z:PZ1.1:120:+"])
  assert t["fl"] == "uni12r" and t["ml"] == ("PZ1.1", 120)


def test_share_with_zero_total_is_na():
  assert summary_by_position.share(3, 4, 3) == 0.75
  assert summary_by_position.share(0, 0, 3) == "NA"
