"""The summary by condition as a LaTeX table, from the result tables.

The settings say what goes in it (`table`):

  table:
    caption: ...          # the caption; ${reads}, ${replicates}, ${same}
                          # and ${compared} are filled in (below)
    same: [arm_a, arm_b]  # ${same} of ${compared}: the samples in which
                          # the two arms give the same value of every
                          # measure of the summary
    group: genome         # a dataset column: a block of rows per value,
                          # in the order of the dataset's samples.tsv
    group_label: ${strain} (${lineage})   # its title, from the dataset
    rows:                 # the columns of the condition, one per row
      - column: error_rate
        format: percent   # (or the value as it is)
        head: [mean error, rate]
    cells:                # mean (smallest--largest) over the replicates
      - arm: arm_a
        measure: template_removed
        head: [template bases, removed]

${reads} is the number of reads of a sample (reads_in of read-simulation
score-reads),
${replicates} the number of replicates of a condition (a range where
they differ). Nothing else in the table is typed in: every number comes
from summary_by_condition.tsv, summary.tsv and scores.tsv.

Usage:
  python3 summary_table.py <results dir> <dataset.yaml> <settings.yaml>

Output: the table (standard output).
"""

import os
import string
import sys

from studylib.dataset import Dataset, read_table
from studylib.settings import load


def number(x):
  return "{:,}".format(int(round(float(x))))


def cell(row, measure):
  return "%s (%s--%s)" % (number(row[measure + "_mean"]),
                          number(row[measure + "_min"]),
                          number(row[measure + "_max"]))


def spread(values):
  """one value, or the range of several"""
  values = sorted(set(values))
  if len(values) == 1:
    return values[0]
  return f"{values[0]}--{values[-1]}"


def same_count(summary, arms, columns, measures):
  """(samples where the two arms agree in every measure, samples)"""
  a, b = arms
  rows = {}
  for r in summary:
    rows.setdefault(r["arm"], {})[tuple(r[c] for c in columns)] = r
  first, second = rows.get(a, {}), rows.get(b, {})
  same = sum(1 for key, r in second.items() if key in first and
             all(r[m] == first[key][m] for m in measures))
  return same, len(second)


def row_value(value, fmt):
  if fmt == "percent":
    return "%g\\%%" % (100 * float(value))
  return value


def numeric_key(value):
  try:
    return (0, float(value), value)
  except ValueError:
    return (1, 0.0, value)


def table(conditions, summary, scores, samples, settings):
  """the lines of the table"""
  spec = settings["table"]
  summary_columns = list(settings["summary"]["columns"])
  measures = list(settings["summary"]["measures"])
  rows, cells = spec["rows"], spec["cells"]
  group = spec["group"]
  fields = {
      "reads": spread([number(s["reads_in"]) for s in scores]),
      "replicates": spread([c["replicates"] for c in conditions]),
  }
  if spec.get("same"):
    fields["same"], fields["compared"] = same_count(
        summary, spec["same"], summary_columns, measures)
  caption = string.Template(spec["caption"]).safe_substitute(fields)
  lines = [r"\begin{table}[htbp]", r"\caption{%s}" % caption,
           r"\footnotesize",
           r"\begin{tabular}{%s}" % ("l" * len(rows) + "r" * len(cells)),
           r"\toprule"]
  for i in range(2):
    heads = [r["head"][i] for r in rows] + [c["head"][i] for c in cells]
    lines.append(" & ".join(heads) + r" \\")
  find = {}
  for c in conditions:
    key = (c[group],) + tuple(c[r["column"]] for r in rows) + (c["arm"],)
    find[key] = c
  label = string.Template(spec["group_label"])
  groups = []
  for s in samples:
    if s[group] not in [g for g, _ in groups]:
      groups.append((s[group], label.safe_substitute(s)))
  width = len(rows) + len(cells)
  for value, title in groups:
    lines.append(r"\midrule")
    lines.append(r"\multicolumn{%d}{l}{%s} \\" % (width, title))
    keys = sorted({tuple(c[r["column"]] for r in rows) for c in conditions
                   if c[group] == value},
                  key=lambda k: [numeric_key(v) for v in k])
    for key in keys:
      found = [find.get((value,) + key + (c["arm"],)) for c in cells]
      if None in found:
        continue
      lines.append(" & ".join(
          [row_value(v, r.get("format")) for v, r in zip(key, rows)] +
          [cell(f, c["measure"]) for f, c in zip(found, cells)]) + r" \\")
  lines += [r"\bottomrule", r"\end{tabular}", r"\end{table}"]
  return lines


def main():
  if len(sys.argv) != 4:
    sys.exit(__doc__)
  results, dataset, settings_path = sys.argv[1:]
  settings = load(settings_path)
  ds = Dataset(dataset)
  # the samples in the order of the table (not sorted by name)
  samples = read_table(ds.resolve(ds.meta["samples"]))[1]
  conditions = read_table(
      os.path.join(results, "summary_by_condition.tsv"))[1]
  summary = read_table(os.path.join(results, "summary.tsv"))[1]
  scores = read_table(os.path.join(results, "scores.tsv"))[1]
  for line in table(conditions, summary, scores, samples, settings):
    print(line)


if __name__ == "__main__":
  main()
