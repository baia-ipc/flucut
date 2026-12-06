"""Tests of the calls on a pileup column, the primer fit and the choice of
the recurrent sites."""

import collections
import os
import sys

import pandas as pd

sys.path.insert(0, os.path.join(os.path.dirname(__file__), "..", "scripts"))

import pileup_calls  # noqa: E402
import pileup_sites  # noqa: E402
from site_places import FAR_LABEL, NEAR_LABEL  # noqa: E402


def test_irma_call():
  call = pileup_calls.irma_call
  assert call(collections.Counter()) == ""
  assert call(collections.Counter(A=95, G=5)) == "A"
  assert call(collections.Counter(A=70, G=30)) == "R"
  assert call(collections.Counter({"-": 60, "A": 40})) == "-"


def test_mismatch_profile():
  p = pileup_calls.mismatch_profile("ACGR", "ACTG")
  assert p == {"mm_total": 1, "mm_5p_half": 0, "mm_3p_half": 1,
               "mm_last4_3p": 1}
  assert pileup_calls.mismatch_profile("ACGR", "AC")["mm_total"] is None


def test_primers_of(tmp_path):
  path = tmp_path / "s.json"
  path.write_text('{"settings": {"primers": [{"name": "Uni12", '
                  '"sequence": "ACGT"}]}}')
  assert pileup_calls.primers_of(str(path)) == {"12": "ACGT"}


def test_recurrent_sites():
  rows = [("S%d" % i, "HA", "r", "3'", 100, 100, FAR_LABEL, 10, 8)
          for i in range(50)]
  rows += [("S1", "PB2", "q", "3'", 50, 50, FAR_LABEL, 2000, 1),
           ("S1", "NP", "p", "3'", 70, 70, FAR_LABEL, 20, 1),
           ("S1", "NA", "o", "3'", 5, 5, NEAR_LABEL, 5000, 1)]
  sites = pd.DataFrame(rows, columns=[
    "sample_id", "gene", "reference", "end", "position", "site_position",
    "place", "reads_mapping", "reads_flucut"])
  far, sel = pileup_sites.recurrent_sites(sites)
  assert list(sel["gene"]) == ["HA", "PB2"]
  targets = pileup_sites.targets_by_sample(far, sel)
  # the five samples with most reads at each site; S1 also has the PB2 site
  assert sum(len(v) for v in targets.values()) == 5 + 1
  assert len(targets["S1"]) >= 1
