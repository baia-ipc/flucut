#!/usr/bin/env python3
"""How often flucut reaches each verdict, by chemistry and by subtype.

The verdicts are the ones flucut wrote; a sample is grouped by what the
dataset says about it, and otherwise by what flucut found in its reads. A
sample in which no site was read at all is counted apart, because it has
no verdict.

Usage:
    verdict_rates.py <results dir>
"""

import os
import sys

import run_files
from studylib.tables import read_tsv, write_tsv

VERDICTS = ("firm", "confirm", "too few reads")


def group_value(row: dict, field: str) -> str:
  return row.get(field, "") or row.get("fc_" + field, "") or "not recorded"


def rates(rows: list[dict], field: str) -> list[dict]:
  out = []
  values = sorted({group_value(r, field) for r in rows})
  for value in ["all"] + values:
    chosen = [r for r in rows
              if value == "all" or group_value(r, field) == value]
    if not chosen:
      continue
    row = {"grouping": field, "group": value, "samples": len(chosen)}
    for name in VERDICTS:
      key = name.replace(" ", "_")
      count = sum(1 for r in chosen if r.get("fc_verdict") == name)
      row[key] = count
      row[key + "_rate"] = count / len(chosen)
    row["no_site_read"] = sum(1 for r in chosen if not r.get("fc_verdict"))
    out.append(row)
  return out


def main() -> None:
  results = sys.argv[1]
  rows = read_tsv(os.path.join(results, run_files.SITES))
  out = rates(rows, "chemistry") + rates(rows, "subtype")
  out.sort(key=lambda r: (r["grouping"], r["group"] != "all", r["group"]))
  write_tsv(os.path.join(results, "verdict_rates.tsv"), out)
  total = next(r for r in out
               if r["grouping"] == "chemistry" and r["group"] == "all")
  print(f"{total['samples']} samples: {total['firm']} firm, "
        f"{total['confirm']} to confirm, {total['too_few_reads']} with "
        f"too few reads, {total['no_site_read']} with no site read")


if __name__ == "__main__":
  main()
