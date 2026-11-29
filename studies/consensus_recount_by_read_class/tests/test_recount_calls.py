"""Tests of the consensus calls of the recount (make test in
code/studies)."""
import os
import sys
import unittest
from collections import Counter

sys.path.insert(0, os.path.join(os.path.dirname(__file__), "..", "scripts"))
from irma_calls import amended_call, majority, share_of  # noqa: E402
from recount_reads import raw_id, top_haplotype  # noqa: E402


class Calls(unittest.TestCase):
  def test_amended(self):
    self.assertEqual(amended_call(Counter(A=90, G=10), 50, 0.2), "A")
    self.assertEqual(amended_call(Counter(A=70, G=30), 50, 0.2), "R")
    self.assertEqual(amended_call(Counter(A=40, G=5), 50, 0.2), "N")

  def test_deletions_count_in_the_total(self):
    # T is 113 of 532 bases (21%) but 113 of 574 reads (19.7%)
    c = Counter({"A": 416, "G": 3, "T": 113, "-": 42})
    self.assertEqual(amended_call(c, 50, 0.2), "A")

  def test_only_called_variants_give_a_code(self):
    c = Counter(A=192, C=323, T=112)
    self.assertEqual(amended_call(c, 50, 0.2, set()), "C")
    self.assertEqual(amended_call(c, 50, 0.2, {"A"}), "M")

  def test_majority_deletion(self):
    self.assertEqual(amended_call(Counter({"-": 80, "A": 60}), 50, 0.2),
                     "-")

  def test_majority_and_share(self):
    self.assertEqual(majority(Counter(A=3, C=3, T=1))[0], "A")
    self.assertAlmostEqual(share_of(Counter(A=6, G=2, T=2), "R"), 0.8)

class Reads(unittest.TestCase):
  def test_raw_id(self):
    self.assertEqual(raw_id("read7_2"), "read7")
    self.assertEqual(raw_id("read7"), "read7")

  def test_top_haplotype_ties_alphabetical(self):
    self.assertEqual(top_haplotype(Counter(GT=4, AC=4, AA=1)), ("AC", 4))
    self.assertEqual(top_haplotype(Counter()), ("", 0))
