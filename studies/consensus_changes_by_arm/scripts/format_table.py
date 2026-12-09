#!/usr/bin/env python3
# (c) 2026 Giorgio Gonnella
"""The tables by site (table_by_site.tsv) of one or more datasets as one
Markdown table.

  format_table.py <out.md> <table_by_site.tsv> ...

A site seen in one sample or run only is not listed: the sites of that
kind of a group are added up in one row. The groups come in the order of
the files.
"""

import csv
import sys

from site_names import COLUMNS

NUMBERS = COLUMNS + ["differences", "sequences", "samples",
                     "also_deletion_arm"]
HEAD = ["Dataset / site", "substitution", "indel", "ambiguity → base",
        "base → ambiguity", "ambiguity → ambiguity", "differences",
        "sequences affected", "samples or runs", "of which also made by the "
        "deletion arm"]


def read(path):
  with open(path, newline="") as handle:
    return list(csv.DictReader(handle, delimiter="\t"))


def cells(row):
  return [row[c] for c in NUMBERS]


def line(label, values):
  return "| " + " | ".join([label] + [str(v) for v in values]) + " |"


def add(rows):
  """The sums of the number columns of rows (sequences and samples are
  not added: they are not counts of changes)."""
  keep = COLUMNS + ["differences", "also_deletion_arm"]
  sums = {c: sum(int(r[c]) for r in rows) for c in keep}
  return sums


def group_lines(rows):
  """The lines of one group from its rows of the table."""
  head = rows[0]
  out = [line(f"**{head['group']}** ({head['site']})", [""] * 9)]
  sites = [r for r in rows[1:] if r["codon_change"] == ""
           and not r["site"].startswith(("all sites", "indels"))]
  single = [r for r in sites if r["samples"] == "1"]
  for r in sites:
    if r in single:
      continue
    out.append(line(f"**{r['site']}**", cells(r)))
    for c in rows:
      if c["site"] == r["site"] and c["codon_change"]:
        out.append(line(f"↳ {c['codon_change']}", cells(c)))
  if single:
    sums = add(single)
    plural = "site" if len(single) == 1 else "sites"
    out.append(line(f"{len(single)} further {plural}, one sample each",
                    [sums[c] for c in COLUMNS]
                    + [sums["differences"], "", "", sums["also_deletion_arm"]]))
  for r in rows:
    if r["site"].startswith(("all sites", "indels")):
      out.append(line(f"**{r['site']}**", cells(r)))
  return out


def main():
  out = ["| " + " | ".join(HEAD) + " |", "|" + "---|" * len(HEAD)]
  for path in sys.argv[2:]:
    rows = read(path)
    groups, current = [], None
    for r in rows:
      if r["site"].endswith("samples") and r["codon_change"] == "" \
          and r["differences"] == "":
        current = []
        groups.append(current)
      current.append(r)
    for g in groups:
      out += group_lines(g)
  with open(sys.argv[1], "w") as handle:
    handle.write("\n".join(out) + "\n")


if __name__ == "__main__":
  main()
