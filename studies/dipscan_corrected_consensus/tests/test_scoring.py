#!/usr/bin/env python3
"""Tests of the scoring of a consensus segment against the truth
(scripts/scoring.py) on a toy segment, and of the table of the
substitutions (scripts/tables.py)."""

import os
import random
import sys

import pandas as pd

HERE = os.path.dirname(__file__)
sys.path.insert(0, os.path.join(HERE, "..", "scripts"))
from alignment import trim_to  # noqa: E402
from scoring import LEFT, outcome, score_segment, span  # noqa: E402
from tables import substitution_counts  # noqa: E402

random.seed(5)
TRUTH = "".join(random.choice("ACGT") for _ in range(400))
DELETION = (150, 249)           # 1-based, inclusive
SUBS = [(60, TRUTH[59], "A" if TRUTH[59] != "A" else "C"),
        (300, TRUTH[299], "G" if TRUTH[299] != "G" else "T")]


def other(base):
  return "A" if base != "A" else "C"


def test_outcome():
  assert outcome("A", "A", "G") == "full base"
  assert outcome("G", "A", "G") == "DI base"
  assert outcome("R", "A", "G") == "mixed with the full base"
  assert outcome("Y", "A", "G") == "mixed without the full base"
  assert outcome("N", "A") == "N"
  assert outcome("-", "A") == "deleted"
  assert outcome(None, "A") == "not reached"
  assert outcome("C", "A") == "other base"


def test_perfect_consensus_has_no_error():
  out, at = score_segment(TRUTH, TRUTH, DELETION, SUBS)
  assert out["assembled"] and out["errors"] == 0
  assert out["carries_deletion"] is False
  assert out["full_base"] == len(TRUTH) - 25
  assert set(at.values()) == {"full base"}


def test_consensus_with_the_deletion():
  cons = TRUTH[:149] + TRUTH[249:]
  out, _ = score_segment(cons, TRUTH, DELETION, SUBS)
  assert out["carries_deletion"] is True
  assert out["deleted"] == 100
  assert out["errors"] == 100
  # every deleted column lies within 60 of a junction (the gap may sit
  # one column off in a repeat)
  assert 98 <= out["junction_errors"] <= 100


def test_substitutions_kept_masked_mixed_and_corrected():
  cons = list(TRUTH)
  cons[SUBS[0][0] - 1] = SUBS[0][2]          # kept
  cons[SUBS[1][0] - 1] = "N"                 # masked
  out, at = score_segment("".join(cons), TRUTH, DELETION, SUBS)
  assert at[SUBS[0][0]] == "DI base" and at[SUBS[1][0]] == "N"
  assert out["n"] == 1 and out["errors"] == 1 - 1 + 1  # the kept base
  counts = substitution_counts(pd.DataFrame(
      {"outcome": ["DI base", "N", "R", "full base", "deleted"]}).assign(
      outcome=lambda d: d.outcome.replace({"R": "mixed with the full base"})))
  assert counts == {"kept": 1, "masked": 1, "mixed": 1, "corrected": 1,
                    "other": 1, "di_substitutions": 5}


def test_errors_inserted_bases_and_ends():
  cons = list(TRUTH)
  cons[LEFT + 4] = other(TRUTH[LEFT + 4])    # a wrong base inside
  cons[3] = other(TRUTH[3])                  # under the left end: left out
  cons.insert(200, "T" if TRUTH[199] != "T" else "A")
  out, _ = score_segment("".join(cons), TRUTH, DELETION, [])
  assert out["other_base"] == 1
  assert out["inserted"] >= 1
  assert out["errors"] == out["other_base"] + out["inserted"]


def test_not_assembled():
  out, at = score_segment(None, TRUTH, DELETION, SUBS)
  assert out == {"assembled": False}
  assert set(at.values()) == {"not assembled"}
  assert score_segment("NNNN", TRUTH, DELETION, SUBS)[0]["assembled"] \
      is False


def test_shorter_consensus_is_not_penalised_at_its_ends():
  cons = TRUTH[40:-40]
  out, _ = score_segment(cons, TRUTH, DELETION, [])
  assert out["errors"] == 0
  assert out["not_reached"] > 0


def test_extension_beyond_the_span_is_not_judged():
  first = TRUTH[40:-40]
  assert span(first, TRUTH) == (41, 360)
  junk = "".join(other(c) for c in TRUTH[:30])
  extended = junk + first
  out, _ = score_segment(extended, TRUTH, DELETION, [], span(first, TRUTH))
  assert out["errors"] == 0
  assert out["columns"] == 320 and out["outside_span"] == 400 - 25 - 320
  assert span("NNN", TRUTH) is None


def test_trim_to_the_aligned_part():
  first = TRUTH[40:-40]
  assert trim_to(first, "GGGGG" + first + "CCCCCCCC") == first
  assert trim_to(first, first) == first


if __name__ == "__main__":
  for name, f in list(globals().items()):
    if name.startswith("test_"):
      f()
      print("ok", name)
