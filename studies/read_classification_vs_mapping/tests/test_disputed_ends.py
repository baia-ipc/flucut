"""Tests of the ends the two methods call differently: which parts are
compared and how an end that cannot be judged is counted."""

import json
import os
import random
import sys

sys.path.insert(0, os.path.join(os.path.dirname(__file__), "..", "scripts"))

import disputed_ends  # noqa: E402
from amplicon_classifier.table import (  # noqa: E402
    TableEnd, TableRead, TableUnit)

RNG = random.Random(1)
RECORD = "".join(RNG.choice("ACGT") for _ in range(300))
REFS = {"R1": (300, 12, 13)}
TAGS = {"fl": "Uni12", "fr": "Uni13", "ol": "internal", "or": "terminal",
        "ml": "R1:30:+", "mr": "R1:270:+", "fs": "+"}


def _unit() -> TableUnit:
  """An amplicon whose two ends the mapping calls the other way round
  from flucut's tags."""
  left = TableEnd("left", 20, "Uni12", 0, "terminal", 2)
  right = TableEnd("right", 280, "Uni13", 0, "internal", 25)
  return TableUnit("R1", False, left, right, 200, "terminal_5p", 0, 200)


def _read(name: str, layout: list) -> TableRead:
  unit = _unit()
  return TableRead(name, 200, [unit], [unit if k else None for k in layout])


def _run(monkeypatch, tmp_path, reads: list, parts: dict) -> tuple:
  summary = {"references": [{"name": "R1", "length": 300, "gene": "HA",
                             "terminus_12_bases": 12,
                             "terminus_13_bases": 13}]}
  (tmp_path / "classifier_summary.json").write_text(json.dumps(summary))
  monkeypatch.setattr(disputed_ends, "read_table", lambda path: iter(reads))
  monkeypatch.setattr(disputed_ends, "parts_with_sequence",
                      lambda path: parts)
  monkeypatch.setattr(disputed_ends, "read_fasta",
                      lambda path: {"R1": RECORD})
  job = ("s", str(tmp_path), "reads.fastq.gz", REFS, 10, "refs.fa",
         "refs.fa")
  return disputed_ends.sample_job(job)


def test_every_differing_end_gets_a_verdict(monkeypatch, tmp_path):
  long_part = (dict(TAGS), RECORD[30:130])
  short_part = (dict(TAGS), RECORD[30:60])
  reads = [_read("a", [1, 1]),      # both parts compared
           _read("b", [1, 0]),      # the second part is not compared
           _read("c", [1])]         # more parts than the layout has
  parts = {"a": [long_part, short_part],
           "b": [long_part, long_part],
           "c": [long_part, long_part]}
  _, rows, counts = _run(monkeypatch, tmp_path, reads, parts)
  # reads a and b: 2 ends of the first part, and of the second part of a
  assert len(rows) == 6
  assert sum(counts.values()) == 6
  short = [r for r in rows if r["probe"] == ""]
  assert len(short) == 2
  assert {r["on_mapping_reference"] for r in short} == {"not placed"}
  assert {r["on_flucut_reference"] for r in short} == {"not placed"}
  long = [r for r in rows if r["probe"]]
  assert all(r["on_mapping_reference"] != "not placed" for r in long)


def test_probe_is_read_towards_the_end_of_the_part():
  seq = RECORD[:100]
  assert disputed_ends.probe_of(seq, 1) == seq[-disputed_ends.PROBE:]
  start = disputed_ends.probe_of(seq, 0)
  assert disputed_ends.other_strand(start) == seq[:disputed_ends.PROBE]
