#!/usr/bin/env python3
"""Tests of the correction of the consensus by read class
(scripts/read_class_correction.py).
"""

import os
import sys
from collections import Counter

import pysam

sys.path.insert(0, os.path.join(os.path.dirname(__file__), "..", "scripts"))
import read_class_correction as rcc  # noqa: E402

PLAIN = "ACGTACGTAC"


def _counts(rows):
  """Counts of a class from {column: 'A:n C:n ...'} (0-based)."""
  c = rcc.Counts(len(PLAIN))
  for i, text in rows.items():
    for item in text.split():
      a, n = item.split(":")
      c.alleles[i, rcc.ALLELES.index(a)] = int(n)
  return c


def _amended():
  return {i + 1: b for i, b in enumerate(PLAIN)}


def test_piece():
  assert rcc.piece("abc_j1") == ("abc", 1)
  assert rcc.piece("abc_j12") == ("abc", 12)
  assert rcc.piece("abc_1") is None


def test_agreement_keeps_the_call():
  f = _counts({2: "G:500"})
  o = _counts({2: "G:30"})
  out, rows = rcc.correct(PLAIN, _amended(), f, o, (9, 0))
  assert out[2] == "G" and rows == []


def test_other_reads_decide_from_20():
  # the flanks carry A, 25 other reads carry the base of C's plain (G)
  f = _counts({2: "A:500"})
  o = _counts({2: "G:25"})
  am = _amended()
  am[3] = "A"              # IRMA called the flanks' base
  out, rows = rcc.correct(PLAIN, am, f, o, (9, 0))
  assert out[2] == "G" and rows[0]["decision"] == "changed"


def test_too_few_other_reads_flags():
  f = _counts({2: "A:500"})
  o = _counts({2: "G:19"})
  am = _amended()
  am[3] = "A"
  out, rows = rcc.correct(PLAIN, am, f, o, (9, 0))
  assert out[2] == "A"
  assert rows[0]["decision"] == "flagged: DI reads only"
  # a column IRMA masked is not flagged
  am[3] = "N"
  out, rows = rcc.correct(PLAIN, am, f, o, (9, 0))
  assert out[2] == "N" and rows == []


def test_codes_only_from_50_and_not_on_c_base():
  f = _counts({2: "A:500"})
  am = _amended()
  am[3] = "A"
  # 60 other reads, majority G, 40% A: a code
  out, _ = rcc.correct(PLAIN, am, f, _counts({2: "G:36 A:24"}), (9, 0))
  assert out[2] == "R"
  # 40 other reads: their majority only
  out, _ = rcc.correct(PLAIN, am, f, _counts({2: "G:24 A:16"}), (9, 0))
  assert out[2] == "G"
  # the majority of the other reads is C's base: no code added
  am[3] = "G"
  out, rows = rcc.correct(PLAIN, am, _counts({2: "T:500"}),
                          _counts({2: "G:36 T:24"}), (9, 0))
  assert out[2] == "G" and rows == []


def test_deletions_need_75_percent():
  # 60% of the reference reads lack the base: not a deletion (IRMA's
  # DEL_T); the majority base is the call
  assert rcc.majority(_counts({0: "-:60 C:40"}).alleles[0]) == "C"
  assert rcc.majority(_counts({0: "-:75 C:25"}).alleles[0]) == "-"


def test_deletion_of_the_other_reads():
  f = _counts({4: "A:1000"})
  o = _counts({4: "-:90 A:10"})
  out, rows = rcc.correct(PLAIN, _amended(), f, o, (9, 0))
  assert out[4] == "-" and rows[0]["decision"] == "changed"


def test_outside_the_region_nothing_changes():
  f = _counts({2: "A:500"})
  o = _counts({2: "G:25"})
  am = _amended()
  am[3] = "A"
  out, rows = rcc.correct(PLAIN, am, f, o, (0, 9))   # columns 1-8 outside
  assert out[2] == "A" and rows == []
  assert rcc.correct(PLAIN, am, f, o, None)[1] == []


def test_insertion_of_the_other_reads():
  f = _counts({3: "T:100"})
  o = _counts({3: "T:40"})
  o.insertions[3] = Counter({"GG": 30})
  out, rows = rcc.correct(PLAIN, _amended(), f, o, (9, 0))
  assert out[3] == "TGG" and rows[0]["decision"] == "insertion changed"


def test_junction_region():
  left = Counter({499: 15, 503: 10, 1200: 5})   # 25 in the bin 490-499?
  right = Counter({1500: 30})
  region = rcc.junction_region(left, right, 2000)
  # ends at 499 and 503 fall in the bins 49 and 50; 15 and 10 reads:
  # neither reaches 20, so only the right junction counts
  assert region == (-1, 1500)
  left[505] = 10
  assert rcc.junction_region(left, right, 2000) == (509, 1500)
  assert rcc.junction_region(Counter(), Counter(), 2000) is None


def test_long_gap_is_not_a_deletion():
  r = pysam.AlignedSegment()
  r.query_name = "y"
  r.query_sequence = "ACGTA"
  r.reference_start = 0
  r.cigarstring = "2M25D3M"
  r.query_qualities = pysam.qualitystring_to_array("I" * 5)
  c = rcc.Counts(40)
  rcc._add(c, r, 40)
  assert c.depth()[2:27].sum() == 0 and c.depth()[27] == 1


def test_counting_a_read():
  r = pysam.AlignedSegment()
  r.query_name = "x_j1"
  r.query_sequence = "TTACGGGTAC"
  r.reference_start = 0
  r.cigarstring = "2S3M2I1M1D2M"
  r.query_qualities = pysam.qualitystring_to_array("I" * 10)
  c = rcc.Counts(len(PLAIN))
  rcc._add(c, r, len(PLAIN))
  # ACG at 0-2, GG inserted after 2, T at 3, deletion at 4, AC at 5-6
  assert [rcc.majority(c.alleles[i]) for i in range(7)] == list("ACGT-AC")
  assert c.insertions[2] == Counter({"GG": 1})


if __name__ == "__main__":
  tests = [f for n, f in sorted(globals().items()) if n.startswith("test_")]
  for t in tests:
    t()
    print(f"ok  {t.__name__}")
  print(f"{len(tests)} tests passed")
