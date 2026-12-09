"""Tests of the common positions of an arm (make test in code/studies)."""
import os
import sys
import unittest

import pandas as pd

sys.path.insert(0, os.path.join(os.path.dirname(__file__), "..", "scripts"))
from common_positions import common_sites, effect_rank  # noqa: E402


def rows(*items):
  return pd.DataFrame(items, columns=["gene", "sample_id", "position",
                                      "effect"])


class CommonSites(unittest.TestCase):
  def test_effect_order(self):
    self.assertLess(effect_rank("missense"), effect_rank("indel"))
    self.assertLess(effect_rank("indel"), effect_rank("synonymous"))
    self.assertLess(effect_rank("synonymous"), effect_rank("unreadable"))

  def test_neighbours_are_one_site_named_by_the_most_changed_position(self):
    t = rows(("PB2", "a", 100, "unreadable"), ("PB2", "b", 100, "unreadable"),
             ("PB2", "c", 103, "unreadable"), ("PA", "a", 100, "indel"))
    got = common_sites(t, 5, 1)
    pb2 = got[got.gene == "PB2"].iloc[0]
    self.assertEqual((pb2.site_position, pb2.samples), (100, 3))
    self.assertEqual(len(got[got.gene == "PA"]), 1)

  def test_a_sample_counts_once_with_its_most_consequential_effect(self):
    t = rows(("HA", "a", 50, "synonymous"), ("HA", "a", 51, "missense"),
             ("HA", "b", 50, "unreadable"))
    got = common_sites(t, 5, 1).iloc[0]
    self.assertEqual((got.samples, got.other_residue, got.unreadable),
                     (2, 1, 1))

  def test_sites_of_fewer_samples_than_the_minimum_are_left_out(self):
    t = rows(("HA", "a", 50, "indel"), ("NA", "a", 20, "indel"),
             ("NA", "b", 20, "indel"))
    self.assertEqual(list(common_sites(t, 5, 2).gene), ["NA"])


if __name__ == "__main__":
  unittest.main()
