#!/usr/bin/env python3
# (c) 2026 Giorgio Gonnella
"""The changes of flucut's default run that the arm removing the internal
primers also makes, counted by site and kind of change.

  table_by_site.py --attributed <attributed_changes.tsv>
      --samples <samples.tsv> --groups <label=subtype-prefix> ...
      --out <dir>

<samples.tsv> has two columns without a header: the sample and its
group. A group is given as label=value of that column; a group with an
empty value takes the samples no earlier group took. A change is counted as
internal priming if the arm `internal-primers-only` makes it (attribution
`internal priming` or `both`) and it is not an indel: an insertion or
deletion is not a base the primer writes. Writes to <dir>:
table_by_site.tsv (a row for each group and site, and for each codon change
at it) and the count of each attribution (attribution_by_group.tsv).
"""

import argparse
import csv
import os
from collections import Counter, defaultdict

from site_names import COLUMNS, codon_change, kind_column, site, site_order

PRIMING = ("internal priming", "both")


def read_rows(path):
  with open(path, newline="") as handle:
    return list(csv.DictReader(handle, delimiter="\t"))


def assign_groups(samples, groups):
  """{sample: group label} for the (sample, group) pairs given."""
  out = {}
  for sample, value in samples:
    for label, wanted in groups:
      if wanted == "" or value == wanted:
        out[sample] = label
        break
  return out


class Cell:
  """The changes of one row of the table."""

  def __init__(self):
    self.kinds = Counter()
    self.samples, self.sequences = set(), set()
    self.also_deletions = 0
    self.with_primer_evidence = 0

  def add(self, row):
    self.kinds[kind_column(row)] += 1
    self.samples.add(row["sample_id"])
    self.sequences.add((row["sample_id"], row["segment"]))
    self.also_deletions += row["attribution"] == "both"
    self.with_primer_evidence += row["cause"] == "internal priming"

  def fields(self):
    return [self.kinds[c] for c in COLUMNS] + [
        sum(self.kinds.values()), len(self.sequences), len(self.samples),
        self.also_deletions, self.with_primer_evidence]


def is_priming(row):
  return row["attribution"] in PRIMING and row["kind"] != "indel"


def count_sites(rows):
  """{(order, site): Cell} and {(order, site, codon change): Cell} of the
  changes counted as internal priming."""
  by_site, by_codon = defaultdict(Cell), defaultdict(Cell)
  for r in rows:
    if is_priming(r):
      by_site[(site_order(r), site(r))].add(r)
      by_codon[(site_order(r), site(r), codon_change(r))].add(r)
  return by_site, by_codon


def total(cells):
  out = Cell()
  for c in cells:
    for k, n in c.kinds.items():
      out.kinds[k] += n
    out.samples |= c.samples
    out.sequences |= c.sequences
    out.also_deletions += c.also_deletions
    out.with_primer_evidence += c.with_primer_evidence
  return out


HEADER = ["group", "site", "codon_change"] + COLUMNS + [
    "differences", "sequences", "samples", "also_deletion_arm",
    "with_primer_evidence"]


def table_rows(label, rows):
  by_site, by_codon = count_sites(rows)
  out = []
  for (order, name), cell in sorted(by_site.items()):
    out.append([label, name, ""] + cell.fields())
    for (o, n, codon), c in sorted(by_codon.items()):
      if (o, n) == (order, name):
        out.append([label, name, codon] + c.fields())
  out.append([label, "all sites", ""] + total(by_site.values()).fields())
  indels = Cell()
  for r in rows:
    if r["attribution"] in PRIMING and r["kind"] == "indel":
      indels.add(r)
  out.append([label, "indels the arm also makes, not attributed", ""]
             + indels.fields())
  return out


def attribution_rows(label, rows):
  n = Counter((r["attribution"], r["kind"] == "indel") for r in rows)
  return [[label, a, "indel" if indel else "not indel", count]
          for (a, indel), count in sorted(n.items())]


def write(path, header, rows):
  with open(path, "w", newline="") as handle:
    out = csv.writer(handle, delimiter="\t")
    out.writerow(header)
    out.writerows(rows)


def main():
  ap = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
  ap.add_argument("--attributed", required=True)
  ap.add_argument("--samples", required=True)
  ap.add_argument("--groups", nargs="+", required=True,
                  help="label=value of the group column")
  ap.add_argument("--out", required=True)
  args = ap.parse_args()
  with open(args.samples, newline="") as handle:
    samples = [(r[0], r[1] if len(r) > 1 else "")
               for r in csv.reader(handle, delimiter="\t") if r]
  groups = [g.split("=", 1) for g in args.groups]
  of = assign_groups(samples, groups)
  rows = read_rows(args.attributed)
  by_group = defaultdict(list)
  for r in rows:
    if r["sample_id"] in of:
      by_group[of[r["sample_id"]]].append(r)
  table, att = [], []
  for label, _ in groups:
    n_samples = sum(1 for s in of.values() if s == label)
    table.append([label, f"{n_samples} samples", ""] + [""] * 9)
    table += table_rows(label, by_group[label])
    att += attribution_rows(label, by_group[label])
  os.makedirs(args.out, exist_ok=True)
  write(os.path.join(args.out, "table_by_site.tsv"), HEADER, table)
  write(os.path.join(args.out, "attribution_by_group.tsv"),
        ["group", "attribution", "kind", "changes"], att)


if __name__ == "__main__":
  main()
