"""Test of the reads taken to begin with a conserved terminus."""

import os
import sys

sys.path.insert(0, os.path.join(os.path.dirname(__file__), "..", "scripts"))

import sweep_table  # noqa: E402


def test_terminus_after_a_short_tail():
  assert sweep_table.TERMINI.match("CCGGGTTATTAGTAGAAACAAGGTTT")
  assert sweep_table.TERMINI.match("GAGCAGAAGCAGGAG")
  assert sweep_table.TERMINI.match("AGCGAAAGCAGGTCA")
  assert not sweep_table.TERMINI.match("A" * 13 + "AGCAGAAGC")
