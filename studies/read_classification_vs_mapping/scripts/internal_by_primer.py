#!/usr/bin/env python3
"""
flucut's internal calls split by the primer flucut reports at the end:
every end flucut calls internal, true or false, is counted under the
primer flucut found there (its tags: fr is Uni13; ff and fl are Uni12,
fl when flucut takes the end for the other side of the amplicon). An
internal end flucut misses (the mapping calls it internal, flucut does
not) has no primer of flucut's, so it is counted under the primer the
mapping finds there.

The counts are over the ends the mapping classifies (as in pooled.tsv),
from the ends recomputed from the per-read tables (end_calls/). The
rows of each end sum to the counts of the stored summaries
(end_origin_counts.tsv, the "all samples" rows of pooled.tsv); the
script stops with an error if they do not.

Usage:
    internal_by_primer.py <results_dir>

Writes precision_recall/internal_by_flucut_primer.tsv: one row per end
and primer, and one per end over all primers, with true calls (tp),
false calls (fp; fp_primer_seen: those the mapping calls terminal),
missed calls (fn), precision, recall (TPR), Wilson intervals and
run-bootstrap intervals.
"""

import os
import sys

import pandas as pd

from end_call_tables import (COMPARED, END_NAMES, load_ends, run_bootstrap,
                             run_of, sample_ids, wilson)
from studylib.tables import read_frame

PRIMER_OF_TAG = {"fr": "Uni13", "ff": "Uni12", "fl": "Uni12"}
PRIMERS = ("Uni13", "Uni12")
COUNTS = ["tp", "fp", "fp_primer_seen", "fn"]
STREAM = 5000            # random numbers of its own for each row


def internal_counts(table: pd.DataFrame) -> pd.DataFrame:
  """Per sample, end and primer: the counts of the class internal.
  `table`: the ends of end_calls/ with a column sample_id."""
  t = table[table.mapping.isin(COMPARED)]
  said = t.flucut == "internal"
  truth = t.mapping == "internal"
  tag = t.flucut_primer.where(said, t.mapping_primer)
  primer = tag.map(PRIMER_OF_TAG)
  counted = said | truth
  if primer[counted].isna().any():
    bad = t[counted & primer.isna()]
    raise SystemExit("internal ends without a primer:\n" + bad.to_string())
  t = t.assign(primer=primer,
               tp=t.ends.where(said & truth, 0),
               fp=t.ends.where(said & ~truth, 0),
               fp_primer_seen=t.ends.where(
                   said & ~truth & (t.mapping == "terminal"), 0),
               fn=t.ends.where(truth & ~said, 0))[counted]
  return t.groupby(["sample_id", "end", "primer"], as_index=False)[
      COUNTS].sum()


def stored_counts(results: str) -> pd.DataFrame:
  """Per end: the counts of the class internal in the stored
  summaries."""
  t = read_frame(f"{results}/end_origin_counts.tsv", empty_is_missing=True)
  t = t[t.mapping.isin(COMPARED)]
  said, truth = t.flucut == "internal", t.mapping == "internal"
  t = t.assign(tp=t.ends.where(said & truth, 0),
               fp=t.ends.where(said & ~truth, 0),
               fp_primer_seen=t.ends.where(
                   said & ~truth & (t.mapping == "terminal"), 0),
               fn=t.ends.where(truth & ~said, 0))
  return t.groupby("end")[COUNTS].sum()


def scored_row(samples: pd.DataFrame, meta: dict, stream: int) -> dict:
  total = samples[COUNTS].sum()
  row = dict(meta, **{k: int(total[k]) for k in COUNTS})
  tp = row["tp"]
  for name, n in (("precision", tp + row["fp"]),
                  ("precision_primer_seen", tp + row["fp_primer_seen"]),
                  ("recall", tp + row["fn"])):
    row[name] = round(tp / n, 6) if n else float("nan")
  for name, n in (("precision", tp + row["fp"]), ("recall", tp + row["fn"])):
    lo, hi = wilson(tp, n)
    row[name + "_wilson_low"], row[name + "_wilson_high"] = \
        round(lo, 6), round(hi, 6)
  per_run = samples.assign(run=samples.sample_id.map(run_of)).groupby(
      "run")[COUNTS].sum().assign(tn=0)
  boot = run_bootstrap(per_run, stream)
  for name in ("precision", "recall"):
    for side in ("low", "high"):
      key = f"{name}_{side}"
      row[f"{name}_run_bootstrap_{side}"] = round(
          float(boot.get(key, float("nan"))), 6)
  row["samples"] = samples.sample_id.nunique()
  return row


def primer_table(counts: pd.DataFrame) -> pd.DataFrame:
  rows, stream = [], STREAM
  for end in END_NAMES:
    at_end = counts[counts.end == end]
    for primer in (*PRIMERS, "all"):
      part = at_end if primer == "all" else at_end[at_end.primer == primer]
      part = part.groupby("sample_id", as_index=False)[COUNTS].sum()
      stream += 1
      rows.append(scored_row(part, {"end": end, "primer": primer}, stream))
  return pd.DataFrame(rows)


def check_sums(table: pd.DataFrame, stored: pd.DataFrame) -> None:
  """The primer rows of each end must sum to the stored counts."""
  for end in END_NAMES:
    rows = table[(table.end == end) & table.primer.isin(PRIMERS)]
    for k in COUNTS:
      mine, theirs = int(rows[k].sum()), int(stored.loc[end, k])
      if mine != theirs:
        raise SystemExit(f"{end} {k}: the primer rows sum to {mine}, "
                         f"the stored summaries give {theirs}")


def main(results: str) -> None:
  frames = []
  for sid in sample_ids():
    frames.append(load_ends(results, sid).assign(sample_id=sid))
  counts = internal_counts(pd.concat(frames, ignore_index=True))
  table = primer_table(counts)
  check_sums(table, stored_counts(results))
  out = f"{results}/precision_recall/internal_by_flucut_primer.tsv"
  table.to_csv(out, sep="\t", index=False)
  print(f"internal calls by flucut's primer written to {out}")


if __name__ == "__main__":
  if len(sys.argv) != 2:
    sys.exit(__doc__)
  main(sys.argv[1])
