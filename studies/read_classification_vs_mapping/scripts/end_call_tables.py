"""The per-sample end tables of end_calls.py, and the scores computed
from a table of end counts (columns end, flucut, mapping, ends).

Precision, recall and F1 are those of flucut's calls, with the mapping
as the yardstick, over the ends compared (paired by their place in the
read). Both methods call an end in the same words: terminal, internal,
not located (a primer whose site cannot be told), no primer.

- precision of class c: of the ends flucut calls c, those the mapping
  calls c; an end the mapping leaves not located, or where it finds no
  primer, counts against flucut (`precision`), or is left out
  (`precision_primer_seen`);
- recall of class c: of the ends the mapping calls c, those flucut
  calls c; an end flucut leaves not located, or where it finds no
  primer, counts as missed.
"""

import os

import numpy as np
import pandas as pd

from summaries import sample_rows
from studylib.tables import read_frame

COMPARED = ("terminal", "internal", "not located", "no primer")
CLASSES = ("terminal", "internal")
END_NAMES = ("5'", "3'")
SEED = 20261128          # of every bootstrap
REPLICATES = 2000
MIN_CASES = 20           # fewer cases: no per-sample share


def sample_ids() -> list[str]:
  return [row["sample_id"] for row in sample_rows()]


_RUNS: dict[str, str] = {}


def run_of(sample_id: str) -> str:
  """The sequencing run of a sample (the dataset's column run; a sample
  without one is a run of its own)."""
  if not _RUNS:
    _RUNS.update({row["sample_id"]: row.get("run") or row["sample_id"]
                  for row in sample_rows()})
  return _RUNS[sample_id]


def table_path(results: str, sample_id: str, kind: str) -> str:
  return os.path.join(results, "end_calls",
                      sample_id.replace("/", "__") + f".{kind}.tsv.gz")


def load_ends(results: str, sample_id: str) -> pd.DataFrame:
  table = read_frame(table_path(results, sample_id, "ends"),
                     empty_is_missing=True)
  for column in ("flucut_distance", "mapping_distance"):
    table[column] = pd.to_numeric(table[column].replace(".", np.nan))
  return table


def load_sites(results: str, sample_id: str) -> pd.DataFrame:
  table = read_frame(table_path(results, sample_id, "sites"),
                     empty_is_missing=True)
  for column in ("flucut_distance", "mapping_distance",
                 "mapping_position", "flucut_position"):
    table[column] = pd.to_numeric(table[column].replace(".", np.nan))
  return table


def class_counts(table: pd.DataFrame, end: str, cls: str) -> dict:
  """True positives, the two kinds of false positives and the false
  negatives of class `cls` at end `end`."""
  t = table[(table.end == end) & table.mapping.isin(COMPARED)]
  said, truth = t.flucut == cls, t.mapping == cls
  other = [c for c in CLASSES if c != cls][0]
  return {"tp": t.ends[said & truth].sum(),
          "fp_other_origin": t.ends[said & (t.mapping == other)].sum(),
          "fp_not_located": t.ends[said & (t.mapping == "not located")]
          .sum(),
          "fp_no_primer": t.ends[said & (t.mapping == "no primer")].sum(),
          "fn": t.ends[truth & ~said].sum(),
          "fn_other_origin": t.ends[truth & (t.flucut == other)].sum(),
          "fn_not_located": t.ends[truth & (t.flucut == "not located")]
          .sum(),
          "fn_no_primer": t.ends[truth & (t.flucut == "no primer")].sum()}


def scores(c) -> dict:
  """Precision, recall and F1 from counts (scalars or arrays)."""
  with np.errstate(invalid="ignore", divide="ignore"):
    tp = np.asarray(c["tp"], float)
    fp = c["fp_other_origin"] + c["fp_not_located"] + c["fp_no_primer"]
    p = tp / (tp + fp)
    p_seen = tp / (tp + c["fp_other_origin"])
    r = tp / (tp + c["fn"])
    f1 = 2 * p * r / (p + r)
  return {"precision": p, "precision_primer_seen": p_seen, "recall": r,
          "f1": f1}


def wilson(k: float, n: float, z: float = 1.959964) -> tuple:
  """Wilson score interval of k successes out of n."""
  if not n:
    return np.nan, np.nan
  p = k / n
  centre = (p + z * z / (2 * n)) / (1 + z * z / n)
  half = z * np.sqrt(p * (1 - p) / n + z * z / (4 * n * n)) / (1 + z * z / n)
  return centre - half, centre + half


def run_bootstrap(per_run: pd.DataFrame, stream: int) -> dict:
  """Percentile intervals (95%) of the pooled scores, resampling the
  runs with replacement: the samples of one run are not independent
  (same library preparation, flow cell and basecalling). `per_run`:
  one row per run with the counts of class_counts(); `stream` makes
  the random numbers of each stratum its own."""
  rng = np.random.default_rng(np.random.SeedSequence([SEED, stream]))
  n = len(per_run)
  picks = rng.integers(0, n, size=(REPLICATES, n))
  sums = {k: per_run[k].to_numpy()[picks].sum(axis=1)
          for k in per_run.columns}
  out = {}
  for name, values in scores(sums).items():
    lo, hi = np.nanpercentile(values, [2.5, 97.5])
    out[name + "_low"], out[name + "_high"] = lo, hi
  return out


def end_call_measures() -> list[dict]:
  """The measures of the end calls (precision_recall/), listed with those of
  sample_measures.tsv in measures.tsv. Counts are those of
  end_origin_counts.tsv: flucut's call against the mapping's."""
  rows = []
  for end, short in (("5'", "5p"), ("3'", "3p")):
    for cls in CLASSES:
      said = f"{end} ends flucut calls {cls}"
      both = f"{short}: flucut {cls}, mapping {cls}"
      rows += [
          {"measure": f"precision_{cls}_{short}",
           "meaning": f"{said} that the mapping calls {cls} (an end "
                      "the mapping leaves not located, or where it "
                      "finds no primer, counts against flucut)",
           "numerator": both,
           "denominator": f"{short}: flucut {cls}, any call of the "
                          "mapping"},
          {"measure": f"precision_primer_seen_{cls}_{short}",
           "meaning": f"the same, over the ends the mapping calls "
                      "terminal or internal",
           "numerator": both,
           "denominator": f"{short}: flucut {cls}, mapping terminal "
                          "or internal"},
          {"measure": f"recall_{cls}_{short}",
           "meaning": f"{end} ends the mapping calls {cls} that flucut "
                      f"calls {cls} (an end flucut leaves not located, "
                      "or where it finds no primer, counts as missed)",
           "numerator": both,
           "denominator": f"{short}: mapping {cls}, any call of flucut"},
          {"measure": f"f1_{cls}_{short}",
           "meaning": f"harmonic mean of precision_{cls}_{short} and "
                      f"recall_{cls}_{short}: 2 precision recall / "
                      "(precision + recall)",
           "numerator": "2 x precision x recall",
           "denominator": "precision + recall"}]
  for row in rows:
    row["values"] = "precision_recall/"
  return rows
