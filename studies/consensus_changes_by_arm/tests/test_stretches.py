"""Tests of the stretches an arm changes (make test in code/studies)."""
import os
import sys
import unittest

import pandas as pd

sys.path.insert(0, os.path.join(os.path.dirname(__file__), "..", "scripts"))
from stretches import common_stretches, effect_rank, stretches  # noqa: E402


def rows(*items):
  return pd.DataFrame(items, columns=["sample_id", "segment", "gene",
                                      "error", "position", "effect"])


class Stretches(unittest.TestCase):
  def test_effect_order(self):
    self.assertLess(effect_rank("missense"), effect_rank("indel"))
    self.assertLess(effect_rank("indel"), effect_rank("synonymous"))
    self.assertLess(effect_rank("synonymous"), effect_rank("unreadable"))

  def test_positions_close_together_are_one_stretch(self):
    t = rows(("a", "1", "PA", "x", 1462, "unreadable"),
             ("a", "1", "PA", "x", 1468, "synonymous"),
             ("a", "1", "PA", "x", 1500, "unreadable"))
    got = stretches(t, 10)
    self.assertEqual(list(zip(got.start, got.end, got.positions)),
                     [(1462, 1468, 2), (1500, 1500, 1)])
    self.assertEqual(got.effect[0], "synonymous")

  def test_an_error_or_a_sample_ends_a_stretch(self):
    t = rows(("a", "1", "PA", "x", 10, "indel"),
             ("a", "1", "PA", "y", 12, "indel"),
             ("b", "1", "PA", "x", 11, "indel"))
    self.assertEqual(len(stretches(t, 10)), 3)


class Common(unittest.TestCase):
  def test_overlapping_stretches_of_samples_are_one(self):
    t = rows(("a", "1", "PA", "x", 100, "indel"),
             ("a", "1", "PA", "x", 105, "unreadable"),
             ("b", "1", "PA", "x", 103, "synonymous"),
             ("c", "1", "PA", "x", 300, "indel"),
             ("c", "1", "NA", "x", 100, "indel"))
    got = common_stretches(stretches(t, 10))
    first = got.iloc[0]
    self.assertEqual((first.gene, first.start, first.end, first.samples),
                     ("PA", 100, 105, 2))
    self.assertEqual((first.indel, first.synonymous), (1, 1))
    self.assertEqual(len(got), 3)

  def test_a_sample_counts_once_with_its_most_consequential_effect(self):
    t = rows(("a", "1", "PA", "x", 100, "unreadable"),
             ("a", "1", "PA", "y", 100, "missense"))
    got = common_stretches(stretches(t, 10)).iloc[0]
    self.assertEqual((got.samples, got.other_residue, got.unreadable),
                     (1, 1, 0))


if __name__ == "__main__":
  unittest.main()
