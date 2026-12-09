"""Tests of the outcome at a site (make test in code/studies)."""
import os
import sys
import unittest

sys.path.insert(0, os.path.join(os.path.dirname(__file__), "..", "scripts"))
from site_outcomes import outcome  # noqa: E402


def row(before, after, attribution):
  return {"aa_before": before, "aa_after": after, "attribution": attribution}


class Outcome(unittest.TestCase):
  def test_no_change_at_the_site(self):
    self.assertEqual(outcome([]), "unchanged")

  def test_a_change_the_arm_makes_is_fixed(self):
    self.assertEqual(outcome([row("K", "I", "internal priming")]), "fixed")
    self.assertEqual(outcome([row("K", "I", "both")]), "fixed")

  def test_the_same_residue(self):
    self.assertEqual(outcome([row("K", "K", "internal priming")]),
                     "same residue")

  def test_a_codon_with_an_n_is_no_call(self):
    self.assertEqual(outcome([row("K", "X", "internal priming")]),
                     "no call")

  def test_a_change_the_arm_does_not_make(self):
    self.assertEqual(outcome([row("K", "I", "neither")]),
                     "not internal priming")


if __name__ == "__main__":
  unittest.main()
