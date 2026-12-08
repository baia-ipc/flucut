#!/usr/bin/env python3
"""The failures and the time of each step.

Usage:
  summary.py
Writes, in results/tables/:
  failures.tsv  one line per sample and step that failed (work/failures/)
  timings.tsv   the start, end and seconds of each step that ran
                (run_info/steps.tsv)
"""

import csv
import glob
import os
from datetime import datetime

from layout import out_dir, tables_dir


def failures():
  rows = []
  for path in sorted(glob.glob(f"{out_dir()}/work/failures/*/*.txt")):
    step = os.path.basename(os.path.dirname(path))
    sample = os.path.basename(path)[:-len(".txt")]
    with open(path) as f:
      rows.append({"step": step, "sample": sample,
                   "message": f.read().strip().replace("\n", " ")})
  return rows


def timings():
  rows = []
  with open(f"{out_dir()}/run_info/steps.tsv") as f:
    for r in csv.DictReader(f, delimiter="\t"):
      a = datetime.fromisoformat(r["started"])
      b = datetime.fromisoformat(r["finished"])
      rows.append({"step": r["step"], "started": r["started"],
                   "finished": r["finished"],
                   "seconds": round((b - a).total_seconds())})
  return rows


def write(path, rows, fields):
  with open(path, "w") as f:
    w = csv.DictWriter(f, fieldnames=fields, delimiter="\t",
                       lineterminator="\n")
    w.writeheader()
    w.writerows(rows)


def main():
  os.makedirs(tables_dir(), exist_ok=True)
  write(f"{tables_dir()}/failures.tsv", failures(),
        ["step", "sample", "message"])
  write(f"{tables_dir()}/timings.tsv", timings(),
        ["step", "started", "finished", "seconds"])
  print(f"{len(failures())} failures")


if __name__ == "__main__":
  main()
