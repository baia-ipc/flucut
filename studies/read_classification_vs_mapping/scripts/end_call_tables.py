"""The per-sample end tables of end_calls.py, and the scores computed
from a table of end counts (columns end, flucut, mapping, ends).

The scores are those of flucut's calls, with the mapping as the
yardstick, over the ends paired by their place in the read. Both methods
call an end in the same words: terminal, internal, no primer. flucut
also calls an end not located (a primer whose site it cannot tell); the
mapping has no such class, so it is not scored, and flucut's
not-located ends are reported as a share of its calls with what the
mapping says of them (not_located_counts()). The mapping can leave an
end undetermined (amplicon_classifier.ends): such an end is excluded
from every score, and counted apart (excluded_counts()).

For a class c, over the ends the mapping classifies:

- TPR (recall): of the ends the mapping calls c, those flucut calls c;
- FPR: of the ends the mapping does not call c, those flucut calls c;
- precision: of the ends flucut calls c, those the mapping calls c;
  `precision_primer_seen` counts only the ends the mapping calls
  terminal or internal.
"""

import os

import numpy as np
import pandas as pd

from summaries import sample_rows
from studylib.tables import read_frame

# the calls of the mapping, all scored, and the one excluded
COMPARED = ("terminal", "internal", "no primer")
UNDETERMINED = "undetermined"
CLASSES = COMPARED
# the calls of flucut
FLUCUT_CALLS = ("terminal", "internal", "not located", "no primer")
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
  """True and false positives and negatives of class `cls` at end `end`,
  over the ends the mapping classifies (`fp_primer_seen`: the false
  positives the mapping calls terminal or internal)."""
  t = table[(table.end == end) & table.mapping.isin(COMPARED)]
  said, truth = t.flucut == cls, t.mapping == cls
  seen = t.mapping.isin(("terminal", "internal"))
  return {"tp": t.ends[said & truth].sum(),
          "fp": t.ends[said & ~truth].sum(),
          "fp_primer_seen": t.ends[said & ~truth & seen].sum(),
          "fn": t.ends[truth & ~said].sum(),
          "tn": t.ends[~truth & ~said].sum()}


def excluded_counts(table: pd.DataFrame, end: str) -> dict:
  """The ends at `end` the mapping leaves undetermined: how many, their
  share of the paired ends there, and flucut's calls of them."""
  t = table[table.end == end]
  paired = t.ends[t.mapping.isin(COMPARED + (UNDETERMINED,))].sum()
  out = t[t.mapping == UNDETERMINED]
  row = {"paired": int(paired), "excluded": int(out.ends.sum()),
         "excluded_share": out.ends.sum() / paired if paired else np.nan}
  for call in FLUCUT_CALLS:
    row["flucut_" + call.replace(" ", "_")] = int(
        out.ends[out.flucut == call].sum())
  return row


def not_located_counts(table: pd.DataFrame, end: str) -> dict:
  """The ends at `end` flucut calls not located, among those the mapping
  classifies: how many, their share of these ends, and the mapping's
  calls of them (and how many it leaves undetermined)."""
  t = table[table.end == end]
  classified = t.ends[t.mapping.isin(COMPARED)].sum()
  out = t[t.flucut == "not located"]
  n = out.ends[out.mapping.isin(COMPARED)].sum()
  row = {"classified": int(classified), "not_located": int(n),
         "not_located_share": n / classified if classified else np.nan}
  for call in (*COMPARED, UNDETERMINED):
    row["mapping_" + call.replace(" ", "_")] = int(
        out.ends[out.mapping == call].sum())
  return row


def scores(c) -> dict:
  """TPR (recall), FPR, precision and F1 from counts (scalars or
  arrays)."""
  with np.errstate(invalid="ignore", divide="ignore"):
    tp = np.asarray(c["tp"], float)
    p = tp / (tp + c["fp"])
    p_seen = tp / (tp + c["fp_primer_seen"])
    r = tp / (tp + c["fn"])
    fpr = np.asarray(c["fp"], float) / (c["fp"] + c["tn"])
    f1 = 2 * p * r / (p + r)
  return {"precision": p, "precision_primer_seen": p_seen, "recall": r,
          "fpr": fpr, "f1": f1}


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
  if n == 0:
    return {}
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
  end_origin_counts.tsv: flucut's call against the mapping's, over the
  ends the mapping classifies (not undetermined)."""
  rows = []
  for end, short in (("5'", "5p"), ("3'", "3p")):
    for cls in CLASSES:
      name = cls.replace(" ", "_")
      both = f"{short}: flucut {cls}, mapping {cls}"
      rows += [
          {"measure": f"recall_{name}_{short}",
           "meaning": f"TPR: {end} ends the mapping calls {cls} that "
                      f"flucut calls {cls}",
           "numerator": both,
           "denominator": f"{short}: mapping {cls}, any call of flucut"},
          {"measure": f"fpr_{name}_{short}",
           "meaning": f"FPR: {end} ends the mapping does not call {cls} "
                      f"that flucut calls {cls}",
           "numerator": f"{short}: flucut {cls}, mapping another class",
           "denominator": f"{short}: mapping another class, any call of "
                          "flucut"},
          {"measure": f"precision_{name}_{short}",
           "meaning": f"{end} ends flucut calls {cls} that the mapping "
                      f"calls {cls}",
           "numerator": both,
           "denominator": f"{short}: flucut {cls}, any class of the "
                          "mapping"},
          {"measure": f"precision_primer_seen_{name}_{short}",
           "meaning": "the same, over the ends the mapping calls "
                      "terminal or internal",
           "numerator": both,
           "denominator": f"{short}: flucut {cls}, mapping terminal "
                          "or internal"},
          {"measure": f"f1_{name}_{short}",
           "meaning": f"harmonic mean of precision_{name}_{short} and "
                      f"recall_{name}_{short}",
           "numerator": "2 x precision x recall",
           "denominator": "precision + recall"}]
    rows.append({"measure": f"excluded_{short}",
                 "meaning": f"{end} ends the mapping leaves undetermined, "
                            "left out of every score above, as a share "
                            "of the paired ends",
                 "numerator": f"{short}: mapping undetermined",
                 "denominator": f"{short}: paired ends"})
  for row in rows:
    row["values"] = "precision_recall/"
  return rows
