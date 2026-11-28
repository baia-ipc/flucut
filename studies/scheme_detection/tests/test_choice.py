"""Tests of the choice table and its summary."""

import os
import sys

sys.path.insert(0, os.path.join(os.path.dirname(__file__), "..", "scripts"))

import choice_summary  # noqa: E402
import choice_table  # noqa: E402


def end(state, termini, tails):
  return {"state": state, "read_ends_with_terminus": termini, "tails": tails}


def test_correct():
  c = choice_table.correct
  assert c("mbt", "mbt", "chosen") == "yes"
  assert c("mbt", "opti", "chosen") == "no"
  assert c("mbt", "uni12-mbt13", "untailed") == "no"
  assert c("none", "uni12-mbt13", "not_found") == "yes"
  assert c("untailed", "uni12-mbt13", "untailed") == "yes"
  assert c("untailed", "mbt", "chosen") == "no"
  assert c("-", "mbt", "chosen") == "-"


def test_row_and_summary():
  choice = {"influenza_a_scheme": "opti", "outcome": "chosen", "reads": 2000,
            "left": end("tailed", 100, {"GTTACGCGCC": 90, "GGGGGG": 2}),
            "right": end("untailed", 0, {})}
  row = choice_table.choice_row("r1", "nanopore", "Opti", "opti", choice)
  head = choice_table.header()
  assert len(row) == len(head)
  assert row[:8] == ["r1", "nanopore", "Opti", "opti", "opti", "chosen",
                     "2000", "yes"]
  assert row[8:16] == ["tailed", "100", "GTTACGCGCC", "90", "0.9000",
                       "GGGGGG", "2", "0.0200"]
  assert row[16:20] == ["untailed", "0", "-", "0"]
  assert row[20] == "NA"
  out = choice_summary.summarise(head, [row, row])
  assert out[1] == ["Opti", "opti", "opti", "chosen", "2", "2", "0", "0"]
