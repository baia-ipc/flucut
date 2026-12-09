"""Tests of the call of IRMA's rule and of the outcomes of the allele weight
test (make test in code/studies)."""
import os
import sys
import unittest

sys.path.insert(0, os.path.join(os.path.dirname(__file__), "..", "scripts"))
from allele_weight import call_from_counts, near_threshold, outcome  # noqa
from allele_weight_summary import OUTCOMES, summary  # noqa: E402


class Call(unittest.TestCase):
  def test_one_base_with_support(self):
    self.assertEqual(call_from_counts({"A": 200, "G": 10}), "A")

  def test_second_allele_from_a_fifth_of_the_reads(self):
    self.assertEqual(call_from_counts({"A": 160, "G": 40}), "R")
    self.assertEqual(call_from_counts({"A": 161, "G": 39}), "A")

  def test_fewer_than_fifty_reads_is_n(self):
    self.assertEqual(call_from_counts({"A": 49}), "N")
    self.assertEqual(call_from_counts({}), "N")

  def test_deletions_count_in_the_share(self):
    self.assertEqual(call_from_counts({"A": 160, "-": 40}), "A")


class Outcome(unittest.TestCase):
  def test_other_reads_give_the_cut_call(self):
    far = {"A": 400, "G": 40}
    self.assertEqual(outcome("N", "A", "N", far),
                     "other reads give the cut call")

  def test_threshold_when_not_explained(self):
    self.assertTrue(near_threshold({"A": 160, "G": 41}))
    self.assertEqual(outcome("A", "R", "A", {"A": 160, "G": 41}),
                     "other reads give the cut call")
    self.assertEqual(outcome("R", "R", "A", {"A": 160, "G": 41}),
                     "near a threshold")

  def test_raw_and_other_calls(self):
    far = {"A": 400, "G": 40}
    self.assertEqual(outcome("A", "A", "G", far),
                     "other reads give the raw call")
    self.assertEqual(outcome("C", "A", "G", far),
                     "other reads give another call")


class Summary(unittest.TestCase):
  def test_counts_by_outcome(self):
    rows = [{"group": "g", "error": "e", "class_name": "N",
             "share_deletion": "0.5", "call_all": "A", "before": "A",
             "outcome": OUTCOMES[0]},
            {"group": "g", "error": "e", "class_name": "N",
             "share_deletion": "0.7", "call_all": "G", "before": "A",
             "outcome": OUTCOMES[2]}]
    row = summary(rows)[0]
    self.assertEqual((row["positions"], row["median_share_deletion"],
                      row["rule_agrees"], row[OUTCOMES[0]], row[OUTCOMES[2]]),
                     (2, 0.6, 0.5, 1, 1))


if __name__ == "__main__":
  unittest.main()
