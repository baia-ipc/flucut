#!/usr/bin/env python3
"""Fit the three thresholds of the rule and evaluate them apart from the
fit, on the samples whose consensus reading the dataset gives.

thresholds_fit.tsv       the thresholds fitted on every sample, beside
                         the ones the settings give, and what each does
                         on those same samples. This is the fit, and is
                         not performance.
holdout.tsv              one split into whole runs: fitted on one part,
                         evaluated on the other
cross_validation.tsv     the folds of two cross-validations by run, with
                         the thresholds each fold fits and what they do
                         on the fold held out
threshold_spread.tsv     how far the fitted thresholds move between folds
out_of_fold.tsv          every sample judged by the rule fitted without
                         its own run: performance on data the thresholds
                         never saw
held_out_verdict_rates.tsv   the out-of-fold verdicts by group

Usage:
    fit_thresholds.py <results dir>
"""

import os
import sys

import numpy as np

import folds
import rule
import run_files
from studylib.tables import read_tsv, write_tsv


def load(results: str) -> tuple:
  """The samples with their labels, the thresholds and the grid."""
  conf = run_files.settings()
  columns = conf["consensus_readings"]
  rows = read_tsv(os.path.join(results, run_files.SITES))
  samples = rule.Samples(rows, columns["frameshift"],
                         columns["extra_bases"])
  return samples, run_files.thresholds(conf), rule.grid(conf), conf


def check_against_flucut(samples: rule.Samples, shipped) -> None:
  """The rule here must be the rule in the program.

  Everything below refits thresholds in Python; if that reimplementation
  did not reproduce what flucut itself decided with the thresholds it
  applies, the refitting would be measuring something else. So the
  verdicts are recomputed at those thresholds and compared with the ones
  flucut wrote, before anything is fitted.
  """
  mine = samples.verdicts(shipped)
  theirs = [r.get("fc_verdict", "") for r in samples.rows]
  wrong = [(samples.rows[i]["sample"], theirs[i],
            rule.VERDICT_NAMES[mine[i]])
           for i in range(len(samples))
           if theirs[i] and theirs[i] != rule.VERDICT_NAMES[mine[i]]]
  if wrong:
    for sample, theirs_i, mine_i in wrong[:10]:
      print(f"  {sample}: flucut said {theirs_i}, the rule here says "
            f"{mine_i}")
    sys.exit(f"the rule here disagrees with flucut on {len(wrong)} of "
             f"{len(samples)} samples; the evaluation would not be "
             f"measuring flucut's rule")
  print(f"the rule here reproduces flucut's own verdict on all "
        f"{len(samples)} samples")


def fit_table(results, samples, shipped, candidates):
  """The fitted thresholds against the ones given, on every sample."""
  fitted, how = rule.fit(samples, candidates, shipped)
  rows = []
  for name, thresholds, is_fit in (
      ("as the program applies them", shipped, False),
      ("fitted on every sample", fitted, True)):
    for label in ("frameshifted", "consensus_wrong"):
      p = rule.performance(samples, thresholds, label)
      rows.append({"rule": name, "label": label,
                   "min_reads": thresholds[0],
                   "min_support": thresholds[1],
                   "min_control_support": thresholds[2], **p,
                   "tied_threshold_triples": how["tied"] if is_fit else "",
                   "score": how["score"] if is_fit else ""})
  rows.sort(key=lambda r: (r["rule"], r["label"]))
  write_tsv(os.path.join(results, "thresholds_fit.tsv"), rows)
  return fitted


def split_row(name, samples, train_mask, test_mask, shipped, candidates):
  """Fit on the training part, evaluate both rules on the held-out one."""
  train, test = samples.subset(train_mask), samples.subset(test_mask)
  fitted, how = rule.fit(train, candidates, shipped)
  row = {"split": name, "n_train": len(train), "n_test": len(test),
         "runs_test": len(set(test.run)),
         "positives_train": int(train.frameshifted.sum()),
         "positives_test": int(test.frameshifted.sum()),
         "fit_min_reads": fitted[0], "fit_min_support": fitted[1],
         "fit_min_control_support": fitted[2],
         "tied_threshold_triples": how["tied"]}
  for tag, thresholds in (("fitted", fitted), ("applied", shipped)):
    p = rule.performance(test, thresholds)
    for key in ("caught", "positives", "sensitivity", "firm_negatives",
                "negatives", "firm_rate", "firm", "confirm", "too_few"):
      row[f"{tag}_{key}"] = p[key]
  return row, fitted


def cross_validation(results, samples, shipped, candidates, conf):
  rows = []
  for name, train, test in folds.leave_one_run_out(samples):
    row, _ = split_row(name, samples, train, test, shipped, candidates)
    row["scheme"] = "leave one run out"
    rows.append(row)
  k, seed = int(conf["splits"]["folds"]), int(conf["splits"]["seed"])
  for name, train, test in folds.grouped_kfold(samples, k, seed):
    row, _ = split_row(name, samples, train, test, shipped, candidates)
    row["scheme"] = f"{k} folds of whole runs"
    rows.append(row)
  rows.sort(key=lambda r: (r["scheme"], r["split"]))
  columns = ["scheme"] + [c for c in rows[0] if c != "scheme"]
  write_tsv(os.path.join(results, "cross_validation.tsv"), rows, columns)
  return rows


def spread(rows, scheme):
  """How far the fitted thresholds move between the folds."""
  out = []
  chosen = [r for r in rows if r["scheme"] == scheme]
  for field in ("fit_min_reads", "fit_min_support",
                "fit_min_control_support"):
    values = np.array([float(r[field]) for r in chosen])
    out.append({"scheme": scheme, "threshold": field[4:],
                "folds": len(values), "min": float(values.min()),
                "median": float(np.median(values)),
                "max": float(values.max()),
                "distinct_values": len(set(values.tolist()))})
  return out


def out_of_fold(results, samples, shipped, candidates):
  """Each sample judged by the rule fitted without its own run."""
  verdict = np.full(len(samples), -1)
  fitted_of = {}
  for name, train, test in folds.leave_one_run_out(samples):
    thresholds, _ = rule.fit(samples.subset(train), candidates, shipped)
    fitted_of[name] = thresholds
    verdict[test] = samples.subset(test).verdicts(thresholds)
  rows = []
  for i, row in enumerate(samples.rows):
    thresholds = fitted_of[samples.run[i]]
    rows.append({"sample": row["sample"], "run": samples.run[i],
                 "chemistry": group_value(row, "chemistry"),
                 "subtype": group_value(row, "subtype"),
                 "frameshifted": bool(samples.frameshifted[i]),
                 "fc_reads": row.get("fc_reads", ""),
                 "fc_support": row.get("fc_support", ""),
                 "fc_control_support": row.get("fc_control_support", ""),
                 "flucut_verdict": row.get("fc_verdict", ""),
                 "out_of_fold_verdict": rule.VERDICT_NAMES[verdict[i]],
                 "fold_min_reads": thresholds[0],
                 "fold_min_support": thresholds[1],
                 "fold_min_control_support": thresholds[2]})
  rows.sort(key=lambda r: r["sample"])
  write_tsv(os.path.join(results, "out_of_fold.tsv"), rows)
  return verdict


def group_value(row: dict, field: str) -> str:
  """The value a sample is grouped by: what the dataset says, else what
  flucut found."""
  return row.get(field, "") or row.get("fc_" + field, "")


def held_out_rates(results, samples, verdict):
  """The out-of-fold verdicts by chemistry and by subtype."""
  rows = []
  for field in ("chemistry", "subtype"):
    values = sorted({group_value(r, field) for r in samples.rows})
    for value in ["all"] + values:
      mask = (np.ones(len(samples), bool) if value == "all"
              else np.array([group_value(r, field) == value
                             for r in samples.rows]))
      n = int(mask.sum())
      if n == 0:
        continue
      row = {"grouping": field, "group": value, "samples": n,
             "frameshifted": int(samples.frameshifted[mask].sum())}
      for k, name in enumerate(rule.VERDICT_NAMES):
        key = name.replace(" ", "_")
        count = int((verdict[mask] == k).sum())
        row[key] = count
        row[key + "_rate"] = count / n
      rows.append(row)
  rows.sort(key=lambda r: (r["grouping"], r["group"] != "all",
                           r["group"]))
  write_tsv(os.path.join(results, "held_out_verdict_rates.tsv"), rows)


def main() -> None:
  results = sys.argv[1]
  samples, shipped, candidates, conf = load(results)
  if len(samples) == 0:
    sys.exit(f"no sample in {results}/{run_files.SITES}")
  print(f"{len(samples)} samples, {int(samples.frameshifted.sum())} "
        f"whose consensus is frameshifted at the site, "
        f"{len(set(samples.run))} runs")
  check_against_flucut(samples, shipped)

  fitted = fit_table(results, samples, shipped, candidates)
  print(f"fitted on every sample: reads >= {fitted[0]}, support >= "
        f"{fitted[1]}, control >= {fitted[2]} (applied: {shipped})")

  train, test, held = folds.holdout(
      samples, int(conf["splits"]["holdout_every"]))
  row, _ = split_row("held-out runs", samples, train, test, shipped,
                     candidates)
  row["runs_held_out"] = " ".join(held)
  write_tsv(os.path.join(results, "holdout.tsv"), [row])

  cv = cross_validation(results, samples, shipped, candidates, conf)
  spreads = []
  for scheme in sorted({r["scheme"] for r in cv}):
    spreads += spread(cv, scheme)
  write_tsv(os.path.join(results, "threshold_spread.tsv"), spreads)

  verdict = out_of_fold(results, samples, shipped, candidates)
  counts = {name: int((verdict == i).sum())
            for i, name in enumerate(rule.VERDICT_NAMES)}
  print(f"out of fold: {counts}")
  held_out_rates(results, samples, verdict)


if __name__ == "__main__":
  main()
