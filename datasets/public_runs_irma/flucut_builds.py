#!/usr/bin/env python3
"""The flucut build of each run of samples.tsv, from the command line and
date its flucut_summary.json records.

Usage: python3 flucut_builds.py <data root> > flucut_builds.tsv

Columns: run, flucut_program (the executable of the command line),
flucut_version (the version it names), run_date, commit (known for the
two builds whose commit is stored beside them; `-` where the executable
was rebuilt since and its commit is not recorded).
"""

import csv
import json
import os
import sys

# executable -> commit of that build (stored beside it)
COMMITS = {
    "rerun/build/bin/flucut": "492d92c2",
    "tools/benchmark-programs/flucut": "d26b9b1f",
    "trimmer_benchmark_runs/bin/flucut": "d26b9b1f",
}


def main(root):
  root = os.path.abspath(root)
  here = os.path.dirname(os.path.abspath(__file__))
  print("\t".join(["run", "flucut_program", "flucut_version", "run_date",
                   "commit"]))
  with open(os.path.join(here, "samples.tsv"), newline="") as handle:
    for row in csv.DictReader(handle, delimiter="\t"):
      run = row["run"]
      path = (f"{root}/processed/flucut-default/raw/public_runs/{run}/"
              "flucut_summary.json")
      with open(path) as f:
        summary = json.load(f)
      program = summary["command"].split()[0]
      relative = os.path.relpath(os.path.realpath(program), root)
      print("\t".join([run, relative, str(summary["version"]),
                       summary["updated"][:10],
                       COMMITS.get(relative, "-")]))


if __name__ == "__main__":
  main(sys.argv[1])
