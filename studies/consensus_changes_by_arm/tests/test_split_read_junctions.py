"""Tests of the junctions found from split reads (make test in code/studies)."""
import os
import sys
import unittest
from unittest import mock

sys.path.insert(0, os.path.join(os.path.dirname(__file__), "..", "scripts"))
import split_read_junctions as S  # noqa: E402


class Junctions(unittest.TestCase):
  def test_reverse_complement(self):
    self.assertEqual(S.reverse_complement("AACG"), "CGTT")

  def test_tails_that_map_far_away_make_a_junction(self):
    tails = [(1000, "T")] * 25 + [(1003, "T")] * 5
    with mock.patch.object(S, "maps_to", return_value=(200, 230)):
      self.assertEqual(S.junctions_at(tails, "ACGT"), [(1000, 200, 30)])

  def test_too_few_tails_make_no_junction(self):
    with mock.patch.object(S, "maps_to", return_value=(200, 230)):
      self.assertEqual(S.junctions_at([(1000, "T")] * 19, "ACGT"), [])

  def test_tails_that_map_near_their_read_end_are_not_split_reads(self):
    with mock.patch.object(S, "maps_to", return_value=(1010, 1040)):
      self.assertEqual(S.junctions_at([(1000, "T")] * 40, "ACGT"), [])

  def test_unmapped_tails_are_dropped(self):
    with mock.patch.object(S, "maps_to", return_value=None):
      self.assertEqual(S.junctions_at([(1000, "T")] * 40, "ACGT"), [])


if __name__ == "__main__":
  unittest.main()
