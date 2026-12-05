#!/usr/bin/env python3
"""
TPR (recall), FPR, precision and F1 of flucut's end calls (terminal,
internal, no primer; 5' and 3' ends) against the mapping, over the ends
the mapping classifies (definitions in end_call_tables.py). The ends
the mapping leaves undetermined are excluded from every score and
reported beside them: how many, their share of the paired ends, and
what flucut called them. flucut's not-located ends, a class the mapping
has not, are reported as a share of its calls, with what the mapping
says of them. With intervals:

- a Wilson interval, which treats every end as independent and is
  therefore far too narrow: ends of one sample, and samples of one run,
  share their library, flow cell and basecalling;
- a bootstrap over the sequencing runs (the samples of a run resampled
  together), which is the interval to quote.

Strata: all samples and each chemistry, from the counts of the mapping
summaries (end_origin_counts.tsv); each segment, and each primer the
mapping finds at an end (Uni13, Uni12), from the ends recomputed from
the per-read tables (end_calls/), with the recomputed total beside them
for comparison. The strata by the primer of the mapping hold only the
ends where the mapping finds a primer: the false calls at ends the
mapping calls no primer are in neither, so their rows do not sum to the
total. internal_by_primer.py splits flucut's internal calls by the
primer flucut reports, in rows that do.

Usage:
    precision_recall.py <results_dir>

Writes, in precision_recall/: pooled.tsv (one row per stratum, end and
class), excluded.tsv (one row per stratum and end: the undetermined
ends and flucut's calls of them), not_located.tsv (one row per stratum
and end: flucut's not-located ends and the mapping's calls of them),
per_sample.tsv (one row per sample,
segment, end and class), per_run.tsv (the same pooled per run, all
segments), same_origin.tsv (the share of the ends both call terminal or
internal with the same call, and of the ends both call internal with
the same primer, with its intervals) and
confusion_matrix.tsv (the cross-table of the end calls, pooled).
"""

import os
import sys

import numpy as np
import pandas as pd

from end_call_tables import (CLASSES, COMPARED, END_NAMES, FLUCUT_CALLS,
                             MIN_CASES, REPLICATES, SEED, UNDETERMINED,
                             class_counts, excluded_counts, load_ends,
                             not_located_counts, run_bootstrap, run_of,
                             sample_ids, scores, wilson)
from studylib.tables import read_frame

COUNTS = ["tp", "fp", "fp_primer_seen", "fn", "tn"]
# the share of the ends with the same call is over these calls
ORIGINS = ("terminal", "internal")
SEGMENTS = ["PB2", "PB1", "PA", "HA", "NP", "NA", "M", "NS"]
CHEMISTRIES = ["R10", "R9", "not recorded"]
# the primers of the mapping at the 3' end, by flucut's tags
MAPPING_PRIMERS = (("fr", "Uni13"), ("ff", "Uni12"))


def stored_table(results: str) -> pd.DataFrame:
  table = read_frame(f"{results}/end_origin_counts.tsv", empty_is_missing=True)
  table["segment"] = "all"
  return table


def recomputed_table(results: str) -> pd.DataFrame:
  frames = []
  for sid in sample_ids():
    t = load_ends(results, sid)
    t = t.groupby(["end", "segment", "flucut", "mapping", "flucut_primer",
                   "mapping_primer"], as_index=False).ends.sum()
    t.insert(0, "sample_id", sid)
    frames.append(t)
  return pd.concat(frames, ignore_index=True)


def per_unit(table: pd.DataFrame, keys: list[str]) -> pd.DataFrame:
  """Counts of each end and class, per group of `keys`."""
  rows = []
  for key, group in table.groupby(keys, sort=True):
    key = key if isinstance(key, tuple) else (key,)
    for end in END_NAMES:
      for cls in CLASSES:
        row = dict(zip(keys, key), end=end, **{"class": cls})
        row.update(class_counts(group, end, cls))
        rows.append(row)
  return pd.DataFrame(rows, columns=[*keys, "end", "class", *COUNTS])


def with_scores(table: pd.DataFrame) -> pd.DataFrame:
  s = scores({k: table[k].to_numpy() for k in COUNTS})
  out = table.copy()
  for name, values in s.items():
    out[name] = np.round(values, 6)
  # per-sample shares over fewer than MIN_CASES cases are not used
  out["precision_cases"] = out.tp + out.fp
  out["recall_cases"] = out.tp + out.fn
  out["fpr_cases"] = out.fp + out.tn
  return out


def pooled_row(samples: pd.DataFrame, meta: dict, stream: int) -> dict:
  """One stratum, end and class: counts summed over its samples,
  scores, intervals and the spread over samples and runs."""
  total = samples[COUNTS].sum()
  row = dict(meta, samples=samples.sample_id.nunique(),
             runs=samples.sample_id.map(run_of).nunique(),
             **{k: int(total[k]) for k in COUNTS})
  s = scores(total)
  row.update({k: round(float(v), 6) for k, v in s.items()})
  for name, k, n in (("precision", total.tp, total.tp + total.fp),
                     ("recall", total.tp, total.tp + total.fn),
                     ("fpr", total.fp, total.fp + total.tn)):
    lo, hi = wilson(k, n)
    row[name + "_wilson_low"], row[name + "_wilson_high"] = \
        round(lo, 6), round(hi, 6)
  per_run = samples.assign(run=samples.sample_id.map(run_of)).groupby(
      "run")[COUNTS].sum()
  row.update({k: round(float(v), 6)
              for k, v in run_bootstrap(per_run, stream).items()})
  scored = with_scores(samples)
  for name, cases in (("precision", "precision_cases"),
                      ("recall", "recall_cases"), ("fpr", "fpr_cases"),
                      ("f1", "recall_cases")):
    v = scored.loc[scored[cases] >= MIN_CASES, name].dropna()
    row[f"{name}_samples_used"] = len(v)
    row[f"{name}_median"] = round(float(v.median()), 6) if len(v) \
        else np.nan
    row[f"{name}_lowest"] = round(float(v.min()), 6) if len(v) else np.nan
    row[f"{name}_highest"] = round(float(v.max()), 6) if len(v) \
        else np.nan
  runs = with_scores(per_run.reset_index())
  v = runs.loc[runs.recall_cases >= MIN_CASES, "recall"].dropna()
  row["recall_run_median"] = round(float(v.median()), 6) if len(v) \
      else np.nan
  row["recall_run_lowest"] = round(float(v.min()), 6) if len(v) else np.nan
  return row


def strata(stored: pd.DataFrame, recomputed: pd.DataFrame,
           chemistry: dict) -> list[tuple[str, str, pd.DataFrame]]:
  """The tables of end counts of each stratum: (kind, name, table)."""
  stored = stored.assign(chemistry=stored.sample_id.map(chemistry))
  out = [("all samples", "all", stored)]
  out += [("chemistry", c, stored[stored.chemistry == c])
          for c in CHEMISTRIES]
  out += [("recomputed, all segments", "all", recomputed)]
  out += [("segment", g, recomputed[recomputed.segment == g])
          for g in SEGMENTS]
  # the ends split by the primer the mapping finds there (flucut's tags:
  # fr Uni13, ff Uni12 facing the 3' end); the ends where it finds none
  # are in neither
  out += [("primer of the mapping, ends where it finds one", name,
           recomputed[recomputed.mapping_primer == tag])
          for tag, name in MAPPING_PRIMERS]
  return out


def end_table(stored: pd.DataFrame, recomputed: pd.DataFrame,
              chemistry: dict, counts, share: str) -> pd.DataFrame:
  """One row per stratum and end, of the counts `counts(table, end)`."""
  rows = []
  for kind, name, table in strata(stored, recomputed, chemistry):
    for end in END_NAMES:
      row = {"stratum": kind, "group": name, "end": end}
      row.update(counts(table, end))
      rows.append(row)
  out = pd.DataFrame(rows)
  out[share] = out[share].round(6)
  return out


def pooled_table(stored: pd.DataFrame, recomputed: pd.DataFrame,
                 chemistry: dict) -> pd.DataFrame:
  rows, stream = [], 0
  for kind, name, table in strata(stored, recomputed, chemistry):
    units = per_unit(table, ["sample_id"])
    for end in END_NAMES:
      for cls in CLASSES:
        stream += 1
        part = units[(units.end == end) & (units["class"] == cls)]
        rows.append(pooled_row(part, {"stratum": kind, "group": name,
                                      "end": end, "class": cls},
                               stream))
  return pd.DataFrame(rows)


def same_origin(stored: pd.DataFrame, recomputed: pd.DataFrame,
                chemistry: dict) -> pd.DataFrame:
  """Ends called terminal or internal by both, with the same call; and
  ends both call internal, with the same primer (recomputed, as
  flucut's tags): pooled, with Wilson and run-bootstrap intervals."""
  called = stored[stored.flucut.isin(ORIGINS)
                  & stored.mapping.isin(ORIGINS)]
  per_sample = called.assign(agree=np.where(
      called.flucut == called.mapping, called.ends, 0)).groupby(
      ["sample_id", "end"], as_index=False)[["agree", "ends"]].sum()
  internal = recomputed[(recomputed.flucut == "internal")
                        & (recomputed.mapping == "internal")]
  same_primer = internal.assign(agree=np.where(
      internal.flucut_primer == internal.mapping_primer, internal.ends,
      0)).groupby(["sample_id", "end"], as_index=False)[
      ["agree", "ends"]].sum()
  rows = []
  groups = [("all samples", "all", per_sample)] + [
      ("chemistry", c, per_sample[per_sample.sample_id.map(chemistry) == c])
      for c in CHEMISTRIES] + [
      ("same primer, both internal", "all", same_primer)]
  rng_stream = 1000
  for kind, name, table in groups:
    for end in ("both",) + END_NAMES:
      # "both": the 5' and the 3' (Uni13) ends; the Uni12 3' ends
      # are counted on their own elsewhere
      t = table[table.end.isin(END_NAMES)] if end == "both" \
          else table[table.end == end]
      t = t.groupby("sample_id", as_index=False)[["agree", "ends"]].sum()
      k, n = t.agree.sum(), t.ends.sum()
      lo, hi = wilson(k, n)
      runs = t.assign(run=t.sample_id.map(run_of)).groupby("run")[
          ["agree", "ends"]].sum().to_numpy()
      rng_stream += 1
      rng = np.random.default_rng(np.random.SeedSequence(
          [SEED, rng_stream]))
      picks = rng.integers(0, len(runs), size=(REPLICATES, len(runs)))
      boot = runs[picks].sum(axis=1)
      share = boot[:, 0] / boot[:, 1]
      shares = (t.agree / t.ends)[t.ends >= MIN_CASES]
      rows.append({"stratum": kind, "group": name, "end": end,
                   "agree": int(k), "called_by_both": int(n),
                   "share": round(k / n, 6),
                   "wilson_low": round(lo, 6),
                   "wilson_high": round(hi, 6),
                   "run_bootstrap_low": round(float(
                       np.percentile(share, 2.5)), 6),
                   "run_bootstrap_high": round(float(
                       np.percentile(share, 97.5)), 6),
                   "median": round(float(shares.median()), 6),
                   "lowest": round(float(shares.min()), 6),
                   "samples": len(t)})
  return pd.DataFrame(rows)


def mapping_column(mapping: str) -> str:
  if mapping in COMPARED or mapping == UNDETERMINED:
    return mapping
  if mapping.startswith("unmapped"):
    return "not influenza"
  return "split otherwise"


def confusion_matrix(stored: pd.DataFrame) -> pd.DataFrame:
  """Square over the classes (a row per call of flucut, a column per
  call of the mapping), then the ends the mapping leaves undetermined
  (excluded from the scores) and the ends not paired."""
  t = stored.assign(column=stored.mapping.map(mapping_column))
  wide = t.pivot_table(index=["end", "flucut"], columns="column",
                       values="ends", aggfunc="sum", fill_value=0)
  columns = [*COMPARED, UNDETERMINED, "split otherwise", "not influenza"]
  wide = wide.reindex(columns=columns, fill_value=0)
  wide["all"] = wide.sum(axis=1)
  order = [(e, c) for e in END_NAMES for c in FLUCUT_CALLS]
  return wide.reindex(order, fill_value=0).reset_index()


def main(results: str) -> None:
  out = f"{results}/precision_recall"
  os.makedirs(out, exist_ok=True)
  samples = read_frame(f"{results}/samples.tsv", empty_is_missing=True)
  chemistry = dict(zip(samples.sample_id, samples.chemistry))
  stored = stored_table(results)
  recomputed = recomputed_table(results)

  pooled_table(stored, recomputed, chemistry).to_csv(
      f"{out}/pooled.tsv", sep="\t", index=False)
  end_table(stored, recomputed, chemistry, excluded_counts,
            "excluded_share").to_csv(f"{out}/excluded.tsv", sep="\t",
                                     index=False)
  end_table(stored, recomputed, chemistry, not_located_counts,
            "not_located_share").to_csv(f"{out}/not_located.tsv",
                                        sep="\t", index=False)
  same_origin(stored, recomputed, chemistry).to_csv(
      f"{out}/same_origin.tsv", sep="\t", index=False)
  confusion_matrix(stored).to_csv(f"{out}/confusion_matrix.tsv", sep="\t",
                                  index=False)

  by_sample = with_scores(per_unit(stored, ["sample_id", "segment"]))
  seg = with_scores(per_unit(recomputed, ["sample_id", "segment"]))
  seg = seg[seg.segment.isin(SEGMENTS)]
  table = pd.concat([by_sample, seg], ignore_index=True)
  table.insert(1, "run", table.sample_id.map(run_of))
  table.insert(2, "chemistry", table.sample_id.map(chemistry))
  table["segment"] = pd.Categorical(table.segment, ["all"] + SEGMENTS)
  order = {sid: i for i, sid in enumerate(samples.sample_id)}
  table = table.sort_values(["sample_id", "segment", "end", "class"],
                            key=lambda c: c.map(order)
                            if c.name == "sample_id" else c)
  table.to_csv(f"{out}/per_sample.tsv", sep="\t", index=False)

  runs = by_sample.assign(run=by_sample.sample_id.map(run_of)).groupby(
      ["run", "end", "class"], as_index=False)[COUNTS].sum()
  runs = with_scores(runs)
  per_run = samples.sample_id.map(run_of).value_counts()
  runs.insert(1, "samples", runs.run.map(per_run))
  runs.to_csv(f"{out}/per_run.tsv", sep="\t", index=False)
  print(f"precision and recall written to {out}")


if __name__ == "__main__":
  if len(sys.argv) != 2:
    sys.exit(__doc__)
  main(sys.argv[1])
