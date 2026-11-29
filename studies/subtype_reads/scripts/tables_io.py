"""Reading the tables of collect.py and writing the summary tables."""

import csv
import os


def load(path):
  with open(path, newline="") as f:
    return list(csv.DictReader(f, delimiter="\t"))


def joined(results):
  """The rows of subtype_reads.tsv with the columns of their sample
  (samples.tsv) added; `series` is "all" where the dataset gives
  none."""
  samples = {r["sample"]: r for r in load(os.path.join(results,
                                                        "samples.tsv"))}
  rows = []
  for r in load(os.path.join(results, "subtype_reads.tsv")):
    row = dict(samples[r["sample"]])
    row.update(r)
    row["series"] = row.get("series") or "all"
    rows.append(row)
  return rows


def counted(rows):
  """The rows with reads counted (a gene flucut counted no read of has
  an empty count)."""
  return [r for r in rows if r["reads"] != ""]


def all_series(rows):
  return sorted({r["series"] for r in rows})


def is_simulated(rows):
  return any(r["expected_second"] != "" for r in rows)


def median(values):
  values = sorted(values)
  return values[len(values) // 2]


def percent(share):
  return "%g%%" % (100 * float(share))


def write(path, header, rows, sort=True):
  """A TSV table; the rows sorted unless their order is given."""
  rows = [[str(v) for v in row] for row in rows]
  with open(path, "w") as f:
    f.write("\t".join(header) + "\n")
    for row in (sorted(rows) if sort else rows):
      f.write("\t".join(row) + "\n")
