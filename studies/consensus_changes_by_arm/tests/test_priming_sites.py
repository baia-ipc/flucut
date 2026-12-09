"""Tests of the internal priming sites read from a flucut summary (make test
in code/studies)."""
import os
import sys
import unittest

import pandas as pd

sys.path.insert(0, os.path.join(os.path.dirname(__file__), "..", "scripts"))
from pool_priming import cluster, recurrent  # noqa: E402
from priming_sites import arm_flucut_dir, depth_of, sites_of  # noqa: E402

SUMMARY = {
    "references": {"sequences": [{"name": "r1", "gene": "HA"},
                                 {"name": "r2", "gene": "HA"}]},
    "all": {
        "sample": {"segments": [{"reference": "r1"}]},
        "internal_sites": [
            {"reference": "r1", "end": "left", "primer": "uni12r",
             "position": 1090, "reads": 20},
            {"reference": "r2", "end": "right", "primer": "uni12r",
             "position": 1090, "reads": 5}],
        "coverage": [
            {"reference": "r1", "depth": {"terminal_plus": [2, 2, 2, 2],
                                          "internal_5p_minus": [0, 0, 2, 2]}},
            {"reference": "r2", "depth": {"terminal_plus": [1, 1]}}]}}


class Origins(unittest.TestCase):
  def test_the_share_of_another_origin_can_be_asked_for(self):
    summary = {"references": SUMMARY["references"],
               "all": {"sample": SUMMARY["all"]["sample"],
                       "coverage": [{"reference": "r1", "depth": {
                           "terminal_plus": [3, 3], "deletion": [1, 1]}}]}}
    row = depth_of("s", summary, ("deletion",))[0]
    self.assertEqual(row["mean_depth"], 4)
    self.assertEqual(row["internal_share"], 0.25)


class Summary(unittest.TestCase):
  def test_arm_directory(self):
    self.assertEqual(arm_flucut_dir("/a/flucut-default/s", "x"),
                     "/a/flucut-x/s")

  def test_only_the_chosen_reference_counts(self):
    sites = sites_of("s", SUMMARY)
    self.assertEqual([(x["reference"], x["end"]) for x in sites],
                     [("r1", "5'")])

  def test_depth_and_internal_share(self):
    (row,) = depth_of("s", SUMMARY)
    self.assertEqual(row["mean_depth"], 3.0)
    self.assertEqual(row["internal_share"], 4 / 12)


class Pooling(unittest.TestCase):
  def test_close_positions_are_one_site(self):
    t = pd.DataFrame({"sample_id": ["a", "b"], "gene": ["HA", "HA"],
                      "end": ["5'", "5'"], "position": [1087, 1090],
                      "reads": [10, 50]})
    r = recurrent(cluster(t))
    self.assertEqual(len(r), 1)
    self.assertEqual((r.site_position.iloc[0], r.samples.iloc[0]), (1090, 2))


if __name__ == "__main__":
  unittest.main()
