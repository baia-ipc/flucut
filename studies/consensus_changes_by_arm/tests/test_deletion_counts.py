"""Tests of the counts of what the deletions-only arm changes (make test in
code/studies)."""
import os
import sys
import unittest

sys.path.insert(0, os.path.join(os.path.dirname(__file__), "..", "scripts"))
from count_events import (length_class, location, region_spans,  # noqa: E402
                          sample_table)
from count_residues import category, where  # noqa: E402
from deletion_events import event_rows, longest_orf, state  # noqa: E402


def diff(column, pos_a, pos_b, kind="indel", near_a=1):
  return {"column": column, "pos_a": pos_a, "pos_b": pos_b, "kind": kind,
          "near_a": near_a}


class Orf(unittest.TestCase):
  def test_open_reading_frame_to_the_stop_codon(self):
    self.assertEqual(longest_orf("CCATGAAATTTTAGCC"), 3)

  def test_a_codon_with_an_n_is_not_a_stop(self):
    self.assertEqual(longest_orf("ATGAAANNNTTTCCC"), 5)

  def test_gaps_are_removed(self):
    self.assertEqual(longest_orf("AT-GAAATTTTAG"), 3)


class FrameState(unittest.TestCase):
  def test_states(self):
    self.assertEqual(state(2280, 759, "PB2"), "intact")
    self.assertEqual(state(1200, 300, "PB2"), "short")
    self.assertEqual(state(2280, 300, "PB2"), "frame broken")


class Events(unittest.TestCase):
  def test_consecutive_columns_with_a_gap_on_one_side_are_one_event(self):
    diffs = [diff(5, 5, None), diff(6, 6, None), diff(7, 7, None),
             diff(9, None, 6)]
    events = event_rows(diffs, "A" * 20, "A" * 20)
    self.assertEqual([(e["side"], e["length"], e["frame"]) for e in events],
                     [("raw", 3, "in frame"), ("arm", 1, "shifts frame")])

  def test_a_long_event_is_a_deleted_region_without_a_frame(self):
    diffs = [diff(k, k, None, "long_indel") for k in range(1, 31)]
    (event,) = event_rows(diffs, "A" * 40, "A" * 10)
    self.assertEqual((event["kind"], event["frame"]), ("deleted region", ""))

  def test_homopolymer_run_of_the_side_that_has_the_bases(self):
    (event,) = event_rows([diff(3, 3, None)], "ACCCCG", "ACCCG")
    self.assertEqual(event["homopolymer"], 4)


class Counts(unittest.TestCase):
  def test_length_classes(self):
    self.assertEqual([length_class(n) for n in (1, 19, 20, 199, 200)],
                     ["1-9", "10-19", "20-49", "50-199", "200 or more"])

  def test_location_relative_to_a_deleted_region(self):
    spans = region_spans([{"kind": "deleted region", "side": "raw",
                           "start": "100", "length": "50", "sample_id": "s",
                           "segment": "1"}])
    def row(pos, segment="1"):
      return {"sample_id": "s", "segment": segment, "pos_before": str(pos),
              "near_before": ""}
    self.assertEqual(location(row(90), spans), "next to a deleted region")
    self.assertEqual(location(row(400), spans),
                     "elsewhere in a segment with a deleted region")
    self.assertEqual(location(row(90, "2"), spans),
                     "segment without a deleted region")

  def test_every_sample_has_a_row_with_the_positions_by_class(self):
    rows = [{"sample_id": "a", "class_name": "N"},
            {"sample_id": "a", "class_name": "base"},
            {"sample_id": "a", "class_name": "N"}]
    got = sample_table([("a", "", ""), ("b", "", "")], rows,
                       {"a": "g", "b": "g"})
    self.assertEqual([(r["sample_id"], r["positions"], r["N"], r["base"])
                      for r in got], [("a", 3, 2, 1), ("b", 0, 0, 0)])


class Residues(unittest.TestCase):
  def test_place_in_the_protein(self):
    self.assertEqual(where("PB2", "73"), "first residues")
    self.assertEqual(where("PB2", "631"), "last residues")
    self.assertEqual(where("PB2", "400"), "middle")
    self.assertEqual(where("HA", "519"), "not placed")

  def test_marker_categories(self):
    def row(before, after, changed="no"):
      return {"status_before": before, "status_after": after,
              "value_changed": changed}
    self.assertEqual(category(row("no anchor", "ok")), "only the arm reads it")
    self.assertEqual(category(row("ok", "ok", "yes")), "both, other value")
    self.assertEqual(category(row("a", "b")), "neither reads it")


if __name__ == "__main__":
  unittest.main()
