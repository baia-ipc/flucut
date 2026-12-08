"""Scores of the end calls of one set against the mapping, from tables of
counted ends (columns end, flucut, mapping, ends; one table per sample).

The definitions are those of read_classification_vs_mapping
(end_call_tables.py): over the ends the mapping classifies (terminal,
internal, no primer), a class c has TP (flucut and the mapping call c),
FP (flucut calls c, the mapping another class), FN (the mapping calls c,
flucut another call, `not located` included) and TN. An end the mapping
leaves undetermined is in no score and counted apart; flucut's `not
located` ends are counted as a share of all paired ends and of the ends
the mapping classifies.
"""

import os
import sys

import numpy as np
import pandas as pd

from score import rates

SCRIPTS = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "..",
                       "read_classification_vs_mapping", "scripts")
sys.path.insert(0, SCRIPTS)
from end_call_tables import (COMPARED, END_NAMES, class_counts,  # noqa: E402
                             not_located_counts, run_bootstrap)

CLASSES = ("terminal", "internal")
BOTH = "both"
COUNTS = ["tp", "fp", "fp_primer_seen", "fn", "tn"]
SCORE_HEADER = ["set", "end", "class", "TP", "FP", "FN", "TN", "TPR", "FPR",
                "precision", "TPR_low", "TPR_high", "FPR_low", "FPR_high",
                "precision_low", "precision_high"]
CALL_HEADER = ["set", "end", "all_ends", "paired", "classified",
               "not_located", "not_located_of_all", "not_located_of_paired",
               "not_located_of_classified"]
ZERO = {k: 0 for k in COUNTS}


def counts_of(table, end, cls):
  """The counts of class `cls` at `end` ("both": 5' and 3' summed) of one
  sample's table, as ints."""
  ends = END_NAMES if end == BOTH else (end,)
  total = dict(ZERO)
  for e in ends:
    for key, value in class_counts(table, e, cls).items():
      total[key] += int(value)
  return total


def pooled(per_sample):
  """The sum of a list of count dicts."""
  total = dict(ZERO)
  for c in per_sample:
    for k in COUNTS:
      total[k] += c[k]
  return total


def per_run_frame(per_sample, runs):
  """One row of counts for each sequencing run (the samples of a run
  share their library and flow cell)."""
  frame = pd.DataFrame([dict(c, run=r) for c, r in zip(per_sample, runs)])
  return frame.groupby("run")[COUNTS].sum()


def interval(per_sample, runs, stream):
  """95% percentile interval of TPR, FPR and precision, resampling the
  runs (empty where there is no run)."""
  if not per_sample:
    return {}
  got = run_bootstrap(per_run_frame(per_sample, runs), stream)
  return {"TPR": (got.get("recall_low"), got.get("recall_high")),
          "FPR": (got.get("fpr_low"), got.get("fpr_high")),
          "precision": (got.get("precision_low"),
                        got.get("precision_high"))}


def score_rows(name, tables, runs):
  """Rows of end_scores.tsv for one set. `tables`: one frame per sample,
  `runs`: the run of each sample."""
  rows, stream = [], 0
  for end in (*END_NAMES, BOTH):
    for cls in CLASSES:
      per_sample = [counts_of(t, end, cls) for t in tables]
      c = pooled(per_sample)
      r = rates(c["tp"], c["fp"], c["fn"], c["tn"])
      stream += 1
      ci = interval(per_sample, runs, stream)
      rows.append([name, end, cls, c["tp"], c["fp"], c["fn"], c["tn"],
                   r["tpr"], r["fpr"], r["precision"],
                   *[x for k in ("TPR", "FPR", "precision")
                     for x in ci.get(k, (None, None))]])
  return rows


def call_rows(name, tables):
  """Rows of end_not_located.tsv for one set: how many ends flucut calls
  not located, of all its ends in the tables (reads that do not map and
  parts not compared included), of the paired ends and of the ends the
  mapping classifies."""
  rows = []
  for end in (*END_NAMES, BOTH):
    ends = END_NAMES if end == BOTH else (end,)
    everything = paired = classified = missing = missing_all = 0
    for t in tables:
      for e in ends:
        u = not_located_counts(t, e)
        sub = t[t.end == e]
        everything += int(sub.ends.sum())
        missing_all += int(sub.ends[sub.flucut == "not located"].sum())
        paired += int(
            sub.ends[sub.mapping.isin(COMPARED + ("undetermined",))].sum())
        classified += u["classified"]
        missing += u["not_located"]
    rows.append([name, end, everything, paired, classified, missing,
                 missing_all / everything if everything else None,
                 missing / paired if paired else None,
                 missing / classified if classified else None])
  return rows


DIFF_HEADER = ["first_set", "other_set", "first_call", "other_call", "ends",
               "mapping_agrees_with_first", "mapping_agrees_with_other",
               "mapping_agrees_with_neither", "mapping_undetermined"]


def difference_rows(table, first_set, other_set):
  """Rows of end_differences.tsv from the counts of end_differences.py (a
  frame with end, first, other, mapping, ends): for each pair of calls
  that differ, the ends and what the mapping says of them."""
  differ = table[table["first"] != table["other"]]
  rows = []
  for (a, b), group in differ.groupby(["first", "other"]):
    total = int(group.ends.sum())
    undetermined = group.mapping == "undetermined"
    first = int(group.ends[(group.mapping == a) & ~undetermined].sum())
    other = int(group.ends[(group.mapping == b) & ~undetermined].sum())
    nothing = int(group.ends[undetermined].sum())
    rows.append([first_set, other_set, a, b, total, first, other,
                 total - first - other - nothing, nothing])
  return rows
