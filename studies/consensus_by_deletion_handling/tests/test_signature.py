#!/usr/bin/env python3
"""Tests of the junction signature (scripts/signature.py,
scripts/across_reads.py).
"""

import os
import random
import sys

import pysam

sys.path.insert(0, os.path.join(os.path.dirname(__file__), "..", "scripts"))
import across_reads  # noqa: E402
from signature import added, far_sides, vote  # noqa: E402
from signature import test_column as signature_of  # noqa: E402

random.seed(7)
CONS = "".join(random.choice("ACGT") for _ in range(600))
# a junction: columns 201-400 deleted (L = 200, R = 401)
JUNCTION = (201, 400, 30)


def test_added():
  assert added("R", "G") == "A"
  assert added("G", "R") == ""
  assert added("A", "-") == "A"
  assert added("N", "A") == ""


def test_far_sides_both_ends():
  # 3 columns into the stretch from its left end: far side 200 away
  assert far_sides([JUNCTION], 203) == [(403, 30, 3)]
  # 2 columns into it from its right end
  assert far_sides([JUNCTION], 399) == [(199, 30, 2)]
  # outside the stretch, or in its middle: no junction near
  assert far_sides([JUNCTION], 150) == []
  assert far_sides([JUNCTION], 300) == []


def test_vote_weighs_reads():
  sides = [(403, 30, 3), (410, 5, 3)]
  assert vote(CONS, sides) == CONS[402]


def test_column_fits_the_far_side():
  # a column k bases into the stretch whose base differs from the far
  # side's (1-based column 200 + k, far side 400 + k)
  k = next(k for k in range(1, 20) if CONS[199 + k] != CONS[399 + k])
  pos, own, far = 200 + k, CONS[199 + k], CONS[399 + k]
  other = next(b for b in "ACGT" if b not in (far, own))
  t = signature_of(CONS, [JUNCTION], pos, far, own)
  assert t["fits_a"] is True and t["predicted"] == far
  t = signature_of(CONS, [JUNCTION], pos, other, own)
  assert t["fits_a"] is False


def _read(name, seq, start, cigar):
  r = pysam.AlignedSegment()
  r.query_name = name
  r.query_sequence = seq
  r.reference_start = start
  r.cigarstring = cigar
  r.query_qualities = pysam.qualitystring_to_array("I" * len(seq))
  return r


def test_read_across_its_junction():
  # a deletion read 101-200 + 401-470, aligned by its left flank with
  # 3 bases of the far side run on past the junction, then clipped
  seq = CONS[100:200] + CONS[400:470]
  r = _read("r1", seq, 100, "103M67S")
  base, far = across_reads.across(r, CONS, 202)   # column L + 2
  assert base == CONS[401] and far == CONS[401]
  # the same read by its right flank, 2 bases of the near side before R
  r = _read("r2", seq, 398, "98S72M")
  base, far = across_reads.across(r, CONS, 400)
  assert base == CONS[199] and far == CONS[199]


def test_read_not_across():
  r = _read("r3", CONS[100:300], 100, "200M")
  assert across_reads.across(r, CONS, 202) is None
  # a clip that lies right next to the alignment is not a junction
  r = _read("r4", CONS[100:240], 100, "110M30S")
  assert across_reads.across(r, CONS, 205) is None


if __name__ == "__main__":
  tests = [f for n, f in sorted(globals().items()) if n.startswith("test_")]
  for t in tests:
    t()
    print(f"ok  {t.__name__}")
  print(f"{len(tests)} tests passed")
