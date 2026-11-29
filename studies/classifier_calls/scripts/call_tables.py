"""Reading and writing the tables of the classifier comparison.

pairs.tsv (written by pair_arms.py from the settings) gives, per pair,
its two arms in the order they are compared, the title of its panel in
the figure, and its name in the dataset's table of changed positions.
"""

import csv


def read_tsv(path, comment=None):
  """the rows of a tab-separated table with a header, as dicts; lines
  starting with <comment> are skipped"""
  with open(path, newline="") as handle:
    lines = [line for line in handle
             if not (comment and line.startswith(comment))]
  return list(csv.DictReader(lines, delimiter="\t"))


def write_tsv(path, fields, rows):
  """write <rows> (dicts) with the columns <fields>, in the order given"""
  with open(path, "w", newline="") as handle:
    writer = csv.DictWriter(handle, fields, delimiter="\t",
                            extrasaction="ignore", lineterminator="\n")
    writer.writeheader()
    writer.writerows(rows)


def read_pairs(path):
  """[pair rows] of pairs.tsv, in the order of the settings"""
  return read_tsv(path)


def arms_of(pairs):
  """{pair: (first arm, second arm)}: a change is read first -> second"""
  return {p["pair"]: (p["arm_1"], p["arm_2"]) for p in pairs}
