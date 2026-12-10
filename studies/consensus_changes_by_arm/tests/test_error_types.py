"""Tests of the kinds of error and of the effect of an indel on the protein
(make test in code/studies)."""
import os
import sys
import unittest

sys.path.insert(0, os.path.join(os.path.dirname(__file__), "..", "scripts"))
from error_counts import by_effect, by_subtype  # noqa: E402
from error_types import (FLANK, LOST, NEITHER,  # noqa: E402
                         SHORT, TRIMMED, depth_causes, distance_to, error_kind,
                         overlaps)
from protein_effect import effect, orf_span  # noqa: E402

# ATG, 8 codons, TAA: 30 bases; the codons are AAA CCC GGG TTT ...
CDS = "ATG" + "AAACCCGGGTTTAAACCCGGGTTT" + "TAA"
# deleting the A at index 3 puts TAA in frame: ATG AAC TAA GGG GGT AA
SHIFTY = "ATGAAACTAAGGGGGTAA"


class Orf(unittest.TestCase):
  def test_span_of_the_longest_frame(self):
    self.assertEqual(orf_span("CC" + CDS), (2, 2 + len(CDS) - 3))

  def test_run_after_a_stop_starts_at_its_first_atg(self):
    self.assertEqual(orf_span("TAACCC" + CDS), (6, 6 + len(CDS) - 3))

  def test_run_from_the_start_of_a_consensus_without_its_5_end(self):
    self.assertEqual(orf_span("AAACCCGGGTAA"), (0, 9))


class Effect(unittest.TestCase):
  def test_whole_codons_removed_keep_the_frame(self):
    frame, stop, before, after = effect(CDS, 6, 6)
    self.assertEqual((frame, stop), ("in frame", "no new stop"))
    self.assertEqual((before, after), (9, 7))

  def test_one_base_removed_shifts_the_frame_and_ends_early(self):
    frame, stop, before, after = effect(SHIFTY, 3, 1)
    self.assertEqual((frame, stop), ("shifts frame", "premature stop"))
    self.assertEqual((before, after), (5, 2))

  def test_frameshift_without_a_stop_before_the_end(self):
    self.assertEqual(effect(CDS, 6, 1)[:2], ("shifts frame", "no new stop"))

  def test_inserted_stop_codon_in_frame(self):
    frame, stop, _, after = effect(CDS, 6, 0, "TGA")
    self.assertEqual((frame, stop, after), ("in frame", "premature stop", 2))

  def test_change_outside_the_coding_sequence(self):
    self.assertEqual(effect("TAACCC" + CDS, 0, 2)[0], "outside")


class Kinds(unittest.TestCase):
  def test_a_lost_region_decides_the_whole_segment(self):
    self.assertEqual(error_kind(True, 500), LOST)

  def test_junction_within_twenty_columns(self):
    self.assertEqual(error_kind(False, 20), FLANK)
    self.assertEqual(error_kind(False, 21), NEITHER)
    self.assertEqual(error_kind(False, None), NEITHER)

  def test_short_parts_where_no_junction_is_near(self):
    self.assertEqual(error_kind(False, 300, True), SHORT)
    self.assertEqual(error_kind(False, None, True), SHORT)
    self.assertEqual(error_kind(False, 300, False), NEITHER)

  def test_a_junction_or_a_lost_region_comes_before_short_parts(self):
    self.assertEqual(error_kind(False, 15, True), FLANK)
    self.assertEqual(error_kind(True, 15, True), LOST)

  def test_span_touching_a_stretch_of_short_parts(self):
    stretches = [(1500, 1609, 59), (None, 900, 30)]
    self.assertTrue(overlaps(stretches, 1600, 1620))
    self.assertFalse(overlaps(stretches, 1610, 1620))
    self.assertFalse(overlaps([], 1, 2))

  def test_trimming_after_short_parts(self):
    self.assertEqual(error_kind(False, 300, False, True), TRIMMED)
    self.assertEqual(error_kind(False, 300, True, True), SHORT)
    self.assertEqual(error_kind(False, 10, False, True), FLANK)

  def test_reads_placed_on_the_other_side_of_a_junction(self):
    self.assertEqual(error_kind(False, 300, False, False, True), FLANK)
    self.assertEqual(error_kind(False, 300, False, True, True), TRIMMED)
    self.assertEqual(error_kind(False, 300, True, False, True), SHORT)
    self.assertEqual(error_kind(True, 300, False, False, True), LOST)

  def test_depth_causes(self):
    row = lambda **k: {"raw": "52", "short_part": "0", "clipped": "0",
                       "removed": "0", "elsewhere": "0", "floor": "50",
                       **{a: str(b) for a, b in k.items()}}
    self.assertEqual(depth_causes(row()), (False, False, False))
    self.assertEqual(depth_causes(row(short_part=3)), (True, False, False))
    self.assertEqual(depth_causes(row(clipped=3)), (True, False, False))
    self.assertEqual(depth_causes(row(short_part=1, clipped=2)),
                     (True, False, False))
    self.assertEqual(depth_causes(row(clipped=2)), (False, False, False))
    self.assertEqual(depth_causes(row(removed=3)), (False, True, False))
    self.assertEqual(depth_causes(row(clipped=1, removed=2)),
                     (False, True, False))
    self.assertEqual(depth_causes(row(elsewhere=3)), (False, False, True))
    self.assertEqual(depth_causes(row(removed=1, elsewhere=2)),
                     (False, False, True))
    self.assertEqual(depth_causes(row(raw=300, removed=5)),
                     (False, False, False))
    self.assertEqual(depth_causes(row(floor="")), (False, False, False))

  def test_distance_to_the_closest_side(self):
    juncs = [(100, 400, 30), (None, 900, 25)]
    self.assertEqual(distance_to(juncs, 110, 112), 10)
    self.assertEqual(distance_to(juncs, 390, 410), 0)
    self.assertIsNone(distance_to([], 1, 2))


class Counts(unittest.TestCase):
  def test_effect_table_counts_events_by_frame_and_stop(self):
    ev = [{"group": "g", "error": LOST, "side": "arm", "length": "30",
           "frame": "in frame", "stop": "no new stop", "cut_frame": "complete",
           "residues_before": "100", "residues_after": "90"},
          {"group": "g", "error": LOST, "side": "arm", "length": "31",
           "frame": "shifts frame", "stop": "premature stop", "cut_frame": "complete",
           "residues_before": "100", "residues_after": "40"}]
    rows = by_effect(ev)
    self.assertEqual(sorted(r["events"] for r in rows), [1, 1])

  def test_subtype_table_counts_samples_with_each_kind(self):
    samples = [{"group": "g", "subtype": "H5N1"},
               {"group": "g", "subtype": "H5N1"}]
    pos = [{"group": "g", "subtype": "H5N1", "error": LOST,
            "sample_id": "a"}]
    row = by_subtype(samples, pos)[0]
    self.assertEqual((row["samples"], row[LOST], row[FLANK]), (2, 1, 0))


if __name__ == "__main__":
  unittest.main()
