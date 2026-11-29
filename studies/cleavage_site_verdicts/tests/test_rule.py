"""Tests of the rule, the splits and the reading of a deposited site."""

import os
import sys

import numpy as np

sys.path.insert(0, os.path.join(os.path.dirname(__file__), "..",
                                "scripts"))

import folds  # noqa: E402
import peptide  # noqa: E402
import rule  # noqa: E402

SHIPPED = (20, 0.45, 0.60)
GRID = ([5, 10, 20], np.array([0.0, 0.45, 0.9]),
        np.array([0.0, 0.6, 0.95]))


def sample(name, run, reads, support, control, control_reads=100,
           disagrees="no", shift="0"):
  return {"sample": name, "run": run, "fc_reads": str(reads),
          "fc_support": str(support), "fc_control_support": str(control),
          "fc_control_reads": str(control_reads),
          "fc_disagrees_with_reference": disagrees, "shift_a": shift}


def samples_of(rows):
  return rule.Samples(rows, "shift_a", "extra")


def test_verdicts():
  s = samples_of([sample("a", "r1", 50, 0.9, 0.9),
                  sample("b", "r1", 5, 0.9, 0.9),
                  sample("c", "r2", 50, 0.2, 0.9),
                  sample("d", "r2", 50, 0.9, 0.1),
                  sample("e", "r2", 50, 0.9, 0.9, disagrees="yes")])
  assert list(s.verdicts(SHIPPED)) == [rule.FIRM, rule.TOO_FEW,
                                       rule.CONFIRM, rule.CONFIRM,
                                       rule.CONFIRM]


def test_control_window_without_reads_does_not_hold_back():
  s = samples_of([sample("a", "r1", 50, 0.9, 0.0, control_reads=0)])
  assert list(s.verdicts(SHIPPED)) == [rule.FIRM]


def test_performance_counts_both_costs():
  s = samples_of([sample("a", "r1", 50, 0.9, 0.9, shift="1"),
                  sample("b", "r1", 50, 0.2, 0.9, shift="2"),
                  sample("c", "r2", 50, 0.9, 0.9),
                  sample("d", "r2", 50, 0.2, 0.9)])
  p = rule.performance(s, SHIPPED)
  assert p["positives"] == 2 and p["caught"] == 1
  assert np.isclose(p["sensitivity"], 0.5)
  assert p["firm_negatives"] == 1 and np.isclose(p["firm_rate"], 0.5)
  assert (p["firm"], p["confirm"], p["too_few"]) == (2, 2, 0)


def test_fit_takes_the_least_restrictive_of_the_tied():
  s = samples_of([sample("a", "r1", 50, 0.2, 0.9, shift="1"),
                  sample("b", "r2", 50, 0.9, 0.9)])
  fitted, how = rule.fit(s, GRID, SHIPPED)
  assert fitted == (5, 0.45, 0.0)
  assert how["tied"] >= 1 and np.isclose(how["score"], 1.0)


def test_fit_without_a_label_keeps_the_thresholds_given():
  s = samples_of([sample("a", "r1", 50, 0.9, 0.9)])
  fitted, how = rule.fit(s, GRID, SHIPPED)
  assert fitted == SHIPPED and how["tied"] == 0


def test_grid_from_the_settings():
  reads, support, control = rule.grid(
      {"grid": {"min_reads": [5, 20],
                "min_support": {"first": 0.0, "last": 0.1, "step": 0.05},
                "min_control_support": {"first": 0.0, "last": 0.1,
                                        "step": 0.1}}})
  assert reads == [5, 20]
  assert list(support) == [0.0, 0.05, 0.1]
  assert list(control) == [0.0, 0.1]


def test_splits_keep_runs_whole():
  rows = [sample(f"s{i}", f"r{i // 2}", 50, 0.9, 0.9,
                 shift="1" if i == 0 else "0") for i in range(8)]
  s = samples_of(rows)
  for _, train, test in folds.leave_one_run_out(s):
    assert not (train & test).any()
    assert len(set(s.run[test])) == 1
  parts = list(folds.grouped_kfold(s, 2, 20261128))
  assert len(parts) == 2
  for _, train, test in parts:
    assert not set(s.run[train]) & set(s.run[test])
  train, test, held = folds.holdout(s, 2)
  assert held and not set(s.run[train]) & set(held)


def test_folds_are_the_same_on_every_run():
  rows = [sample(f"s{i}", f"r{i}", 50, 0.9, 0.9,
                 shift="1" if i < 2 else "0") for i in range(6)]
  s = samples_of(rows)
  first = [sorted(s.run[test]) for _, _, test in
           folds.grouped_kfold(s, 3, 20261128)]
  again = [sorted(s.run[test]) for _, _, test in
           folds.grouped_kfold(s, 3, 20261128)]
  assert first == again


def test_deposited_site_is_read_in_any_frame():
  before = "SPQRERRRKR"
  seq = "A" + "".join({"S": "TCA", "P": "CCA", "Q": "CAA", "R": "CGT",
                       "E": "GAA", "K": "AAA", "G": "GGT", "L": "CTT",
                       "F": "TTT", "A": "GCT", "I": "ATT"}[c]
                      for c in before + "GLFGAIAG")
  site = peptide.site_of(seq)
  assert site["peptide"] == "GLFGAIAG" and site["intact"]
  assert site["before"] == before
  assert peptide.is_multibasic(before[-8:])
  assert not peptide.is_multibasic("NVPSRSSR")
  assert peptide.basic("QRERRRKR") == 6


def test_no_fusion_peptide():
  site = peptide.site_of("ACGT" * 30)
  assert site["why"] == "no fusion peptide in the record"
