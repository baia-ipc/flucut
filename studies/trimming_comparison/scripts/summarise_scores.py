"""One row per sample and arm, and the spread over the replicates.

From the scores of each arm on each sample (scores.tsv, from read-simulation
score-reads; the untrimmed reads as the arm `untrimmed`) and the primer
bases which are not the template by kind of read (kept_by_kind.tsv), it writes:

- summary.tsv: one row per sample and arm, the sample named by the
  dataset columns of `summary.columns`, with the measures of
  `summary.measures`;
- summary_by_condition.tsv (if `summary.replicate` names one of those
  columns): one row per condition (the other columns) and arm, with the
  number of replicates and the mean, the standard deviation (n - 1), the
  smallest and the largest value of each measure over them.

A measure is a column of scores.tsv, or one of primer_not_template_in,
primer_not_template_kept (the sums of kept_by_kind.tsv over the kinds)
and primer_not_template_removed_share (1 - kept / in); NA where an arm
has none (the untrimmed reads). Rows are sorted by the columns
(numerically where every value is a number), the arm (in the order of
the settings) and the replicate.

Usage:
  python3 summarise_scores.py <results dir> <dataset.yaml> <settings.yaml>
"""

import os
import statistics
import sys

from studylib.dataset import Dataset, read_table
from studylib.settings import load

KINDS = ["primer_not_template_in", "primer_not_template_kept",
         "primer_not_template_removed_share"]


def text(x):
  if x is None:
    return "NA"
  if isinstance(x, float):
    return "%.6g" % x
  return str(x)


def number(value):
  try:
    return int(value)
  except ValueError:
    return float(value)


def kind_measures(kinds):
  """sample, arm -> the measures of KINDS"""
  sums = {}
  for row in kinds:
    s = sums.setdefault((row["sample"], row["arm"]), [0, 0])
    s[0] += int(row["primer_not_template_in"])
    s[1] += int(row["primer_not_template_kept"])
  return {key: dict(zip(KINDS, [n_in, n_kept,
                                1 - n_kept / n_in if n_in else None]))
          for key, (n_in, n_kept) in sums.items()}


def summary_rows(scores, kinds, samples, columns, measures):
  """one dict per sample and arm: the columns, arm and the measures"""
  by_kind = kind_measures(kinds)
  rows = []
  for score in scores:
    sample, arm = score["label"].rsplit(":", 1)
    row = {c: samples[sample][c] for c in columns}
    row["arm"] = arm
    extra = by_kind.get((sample, arm), {})
    for m in measures:
      if m in KINDS:
        row[m] = extra.get(m)
      else:
        row[m] = number(score[m])
    rows.append(row)
  return rows


def ordering(rows, columns, replicate, arms):
  """the sort key of the rows: the columns other than the replicate
  (numerically where every value is a number), the arm in the order of
  <arms>, then the replicate"""
  numeric = {}
  for c in columns:
    try:
      for r in rows:
        float(r[c])
      numeric[c] = True
    except ValueError:
      numeric[c] = False

  def value(r, c):
    return float(r[c]) if numeric[c] else r[c]

  def key(r):
    first = [value(r, c) for c in columns if c != replicate]
    rank = arms.index(r["arm"]) if r["arm"] in arms else len(arms)
    last = [value(r, replicate)] if replicate in r else []
    return first + [rank, r["arm"]] + last
  return key


def by_condition(rows, columns, replicate, measures):
  """one dict per condition and arm, over the replicates"""
  keys = [c for c in columns if c != replicate] + ["arm"]
  groups = {}
  for r in rows:
    groups.setdefault(tuple(r[k] for k in keys), []).append(r)
  out = []
  for key, members in groups.items():
    line = dict(zip(keys, key))
    line["replicates"] = len(members)
    for m in measures:
      values = [r[m] for r in members if r[m] is not None]
      line[m + "_mean"] = statistics.mean(values) if values else None
      line[m + "_sd"] = statistics.stdev(values) if len(values) > 1 \
          else None
      line[m + "_min"] = min(values) if values else None
      line[m + "_max"] = max(values) if values else None
    out.append(line)
  return out


def write(path, header, rows):
  with open(path, "w") as f:
    f.write("\t".join(header) + "\n")
    for r in rows:
      f.write("\t".join(text(r[c]) for c in header) + "\n")


def main():
  if len(sys.argv) != 4:
    sys.exit(__doc__)
  results, dataset, settings_path = sys.argv[1:]
  settings = load(settings_path)
  summary = settings["summary"]
  columns = list(summary.get("columns") or ["sample"])
  measures = list(summary["measures"])
  replicate = summary.get("replicate")
  if replicate is not None and replicate not in columns:
    sys.exit(f"summary.replicate {replicate} is not one of summary.columns")
  arms = ["untrimmed"] + [a["name"] for a in settings["arms"]]
  samples = {s["sample"]: s for s in Dataset(dataset).samples}
  scores = read_table(os.path.join(results, "scores.tsv"))[1]
  kinds_path = os.path.join(results, "kept_by_kind.tsv")
  kinds = read_table(kinds_path)[1] if os.path.exists(kinds_path) else []
  rows = summary_rows(scores, kinds, samples, columns, measures)
  rows.sort(key=ordering(rows, columns, replicate, arms))
  write(os.path.join(results, "summary.tsv"),
        columns + ["arm"] + measures, rows)
  if replicate is None:
    return
  conditions = by_condition(rows, columns, replicate, measures)
  conditions.sort(key=ordering(conditions, [c for c in columns
                                            if c != replicate], None, arms))
  header = [c for c in columns if c != replicate] + ["arm", "replicates"]
  for m in measures:
    header += [m + "_mean", m + "_sd", m + "_min", m + "_max"]
  write(os.path.join(results, "summary_by_condition.tsv"), header,
        conditions)


if __name__ == "__main__":
  main()
