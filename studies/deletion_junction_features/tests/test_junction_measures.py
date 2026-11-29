"""Tests of the junction measures (make test in code/studies)."""
import os
import sys
import unittest
from collections import Counter

import numpy as np

sys.path.insert(0, os.path.join(os.path.dirname(__file__), "..", "scripts"))
from junction_measures import (breakpoints, cluster_junctions,  # noqa: E402
                               inside_sequence, internal_intervals,
                               microhomology, nearest_distance,
                               terminal_distances)
from deletion_reads.junctions import (matched_samples,  # noqa: E402
                                      random_junctions)
from junction_sequences import adapted_sequence, position_map  # noqa: E402


class InternalIntervals(unittest.TestCase):
  def test_plain_and_several(self):
    self.assertEqual(internal_intervals("100-200,300-400"),
                     [(100, 200), (300, 400)])

  def test_interval_before_reference_start_is_dropped(self):
    self.assertEqual(internal_intervals("-1-893"), [])
    self.assertEqual(internal_intervals("-1-9,50-60"), [(50, 60)])

  def test_empty(self):
    self.assertEqual(internal_intervals(""), [])


class InsideSequence(unittest.TestCase):
  def test_intervals_past_an_end_are_dropped(self):
    start = np.array([10, -1, 90, 1, 0])
    end = np.array([20, 50, 101, 100, 30])
    self.assertEqual(inside_sequence(start, end, 100).tolist(),
                     [True, False, False, True, False])


class Microhomology(unittest.TestCase):
  def test_none(self):
    # kept AAAA | deleted CCCCC | kept GGGG
    self.assertEqual(microhomology("AAAACCCCCGGGG", 5, 9), 0)

  def test_shared_stretch_on_the_right(self):
    # deletion [5, 9] = "TGCCC"; the bases after it are "TGAA": the
    # first two deleted bases equal the two after the deletion
    self.assertEqual(microhomology("AAAATGCCCTGAA", 5, 9), 2)

  def test_shared_stretch_on_the_left(self):
    # the two bases before the deletion ("TG") equal its last two
    self.assertEqual(microhomology("AATGCCCTGAAAA", 5, 9), 2)

  def test_same_value_wherever_the_gap_is_placed(self):
    seq = "GACATTCGTACCGATTCGAAGTC"
    # the read GACATTCG + AAGTC: deleting [9, 18] or the same deletion
    # moved inside the shared stretch "ATTCG" gives the same read
    values = set()
    for shift in range(-4, 1):
      s, e = 9 + shift, 18 + shift
      read = seq[:s - 1] + seq[e:]
      self.assertEqual(read, seq[:8] + seq[18:])
      values.add(microhomology(seq, s, e))
    self.assertEqual(values, {5})

  def test_at_most_the_deletion(self):
    self.assertEqual(microhomology("AAAAAAAAAA", 4, 5), 2)

  def test_n_does_not_match(self):
    self.assertEqual(microhomology("AAAANCCCCNGGG", 5, 9), 0)

  def test_breakpoints(self):
    self.assertEqual(breakpoints(146, 2124), (145, 2125))


class Clustering(unittest.TestCase):
  def test_groups_within_tolerance(self):
    counts = Counter({(100, 2000): 50, (102, 1998): 5, (110, 2000): 3,
                      (500, 900): 2})
    junctions, assigned = cluster_junctions(counts, 5)
    self.assertEqual(junctions[0], (100, 2000, 55, 2))
    self.assertEqual(len(junctions), 3)
    self.assertEqual(assigned[(102, 1998)], 0)
    self.assertNotEqual(assigned[(110, 2000)], 0)

  def test_independent_of_input_order(self):
    a = Counter({(100, 2000): 4, (104, 2004): 4, (108, 2008): 4})
    b = Counter(dict(reversed(list(a.items()))))
    self.assertEqual(cluster_junctions(a, 5)[0],
                     cluster_junctions(b, 5)[0])


class Distances(unittest.TestCase):
  def test_nearest(self):
    sites = np.array([100, 500, 900])
    self.assertEqual(nearest_distance(480, sites), 20)
    self.assertEqual(nearest_distance(50, sites), 50)
    self.assertEqual(nearest_distance(2000, sites), 1100)
    self.assertEqual(nearest_distance(10, np.array([], dtype=int)), -1)

  def test_terminal(self):
    # record of 2341 bases holding both termini (12 and 13 bases):
    # L = 150 is 138 bases after the Uni12 terminus, R = 2200 is 129
    # bases before the first base of the Uni13 terminus (2329)
    self.assertEqual(terminal_distances(150, 2200, 2341, 12, 13),
                     (138, 129))


class Sequences(unittest.TestCase):
  def test_adapted_keeps_positions(self):
    record = "AAAACCCCGGGGTTTT"
    consensus = "ACCTCGGGGTTT"       # one substitution, one insertion
    seq, ident = adapted_sequence(record, consensus)
    self.assertEqual(len(seq), len(record))
    self.assertEqual(seq[:4], "AAAA")
    self.assertGreater(ident, 0.85)

  def test_adapted_ignores_ambiguity_codes(self):
    record = "ACGTACGTACGTACGT"
    seq, _ = adapted_sequence(record, "ACGTNCGTACGTRCGT")
    self.assertEqual(seq, record)

  def test_long_deletion_does_not_lower_identity(self):
    record = "ACGTTGCAAGCT" * 20
    consensus = record[:60] + record[180:]
    _, ident = adapted_sequence(record, consensus)
    self.assertEqual(ident, 1.0)

  def test_position_map(self):
    m, ident = position_map("AAACCCGGG", "AAACCTCGGG")
    self.assertEqual(m[1], 1)
    self.assertEqual(m[9], 10)
    self.assertGreater(ident, 0.9)


class Recurrence(unittest.TestCase):
  def test_matches_other_samples_only(self):
    L = np.array([100, 103, 300, 108, 100])
    R = np.array([2000, 2004, 2000, 2000, 2000])
    S = np.array([0, 1, 2, 3, 0])
    m = matched_samples(L, R, S, 5)
    self.assertEqual(list(m[0]), [1])
    self.assertEqual(list(m[1]), [0, 3])
    self.assertEqual(list(m[2]), [])

  def test_random_junctions_respect_minimum(self):
    rng = np.random.default_rng(1)
    a, b = random_junctions(np.array([100, 150]), np.array([180, 2000]),
                            50, 100, rng)
    self.assertTrue(np.all(b - a - 1 >= 100))
