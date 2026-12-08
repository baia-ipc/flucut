#!/usr/bin/env python3
"""Tests of the consensus FASTA files (scripts/irma_consensus.py,
scripts/dipscan_consensus.py)."""

import os
import sys
import tempfile

HERE = os.path.dirname(__file__)
sys.path.insert(0, os.path.join(HERE, "..", "scripts"))
from dipscan_consensus import corrected_by_sample, merge  # noqa: E402
from fasta_io import by_gene, gene, read_fasta  # noqa: E402
from irma_consensus import consensus_records, irma_number  # noqa: E402


def test_irma_numbers():
  assert irma_number("PB2", "H3N2") == 1
  assert irma_number("PB2", "B/Victoria") == 2
  assert irma_number("PB1", "B/Victoria") == 1
  assert irma_number("NS", "B/Victoria") == 8


def _write(path, text):
  os.makedirs(os.path.dirname(path), exist_ok=True)
  with open(path, "w") as f:
    f.write(text)


def test_consensus_records_follow_the_reference():
  d = tempfile.mkdtemp()
  _write(f"{d}/ref.fasta", ">V_seg1_PB2\nAC\n>V_seg2_PB1\nAC\n>V_seg3_PA\nAC\n")
  # influenza B: IRMA's segment 1 is PB1, 2 is PB2; PA (3) is missing
  _write(f"{d}/irma/amended_consensus/out_1.fa", ">out_1\nccgg\n")
  _write(f"{d}/irma/amended_consensus/out_2.fa", ">out_2\nAATT\n")
  recs = consensus_records(f"{d}/irma", "B/Victoria", f"{d}/ref.fasta", "s")
  assert recs == [("s V_seg1_PB2", "AATT"), ("s V_seg2_PB1", "CCGG"),
                  ("s V_seg3_PA", "N")]
  assert gene(recs[1][0]) == "PB1" and by_gene(recs)["PA"] == "N"


def test_dipscan_segments_replace_those_of_irma():
  d = tempfile.mkdtemp()
  _write(f"{d}/dipscan.fasta", ">s V_seg3_PA\nACNT\n")
  corrected = corrected_by_sample(f"{d}/dipscan.fasta")
  before = [("s V_seg2_PB1", "AAAA"), ("s V_seg3_PA", "ACGT")]
  merged, replaced = merge(before, corrected["s"])
  assert merged == [("s V_seg2_PB1", "AAAA"), ("s V_seg3_PA", "ACNT")]
  assert replaced == [("s V_seg3_PA", "ACGT", "ACNT")]
  assert corrected_by_sample(f"{d}/missing.fasta") == {}
  assert read_fasta(f"{d}/dipscan.fasta") == [("s V_seg3_PA", "ACNT")]


if __name__ == "__main__":
  for name, f in list(globals().items()):
    if name.startswith("test_"):
      f()
      print("ok", name)
