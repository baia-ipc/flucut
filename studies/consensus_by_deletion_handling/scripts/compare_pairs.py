#!/usr/bin/env python3
"""Compare the consensus of every pair of arms (A, B, C, D) directly, the
amended consensus of each segment of each sample, column by column
(compare.py).

Usage:
  compare_pairs.py [--jobs <n>]
After the arms have run. A pair of arms is compared in a sample only if
both have run.

Writes results/tables/pairs.tsv, one line per pair of arms,
sample and segment: the segments assembled on another IRMA reference in
the two arms are counted as such and not aligned; for the others, the
columns that differ by kind (see compare.py), where a long indel is
counted once, and the number of N in each consensus.
"""

import csv
import itertools
import os
import sys
from multiprocessing import Pool


import layout as arms  # noqa: E402
from compare import compare_segment  # noqa: E402
from irma_before_after.irma_output import GENES, IrmaRun  # noqa: E402

RUNS = ["a", "b", "c", "d"]
KINDS = ["substitution", "indel", "long_indel", "length", "support_lost",
         "support_gained", "ambiguity_appeared", "ambiguity_gone",
         "ambiguity_changed", "plain_only"]


def run_of(arm, sid, row):
  return IrmaRun(arms.irma_dir(arm, sid, row))


def tally(rows):
  """Counts by kind; the columns of a long indel count once."""
  n = dict.fromkeys(KINDS, 0)
  long_runs = set()
  for r in rows:
    if r["kind"] == "long_indel":
      long_runs.add((r["run_start"], r["pos_a"] is None))
    else:
      n[r["kind"]] += 1
  n["long_indel"] = len(long_runs)
  return n


def compare_sample(row):
  sid = row["sample_id"]
  runs = {a: run_of(a, sid, row) for a in RUNS}
  runs = {a: r for a, r in runs.items() if os.path.isdir(r.path)}
  out = []
  for x, y in itertools.combinations(RUNS, 2):
    if x not in runs or y not in runs:
      continue
    for n, gene in GENES.items():
      px, py = runs[x].plain(n), runs[y].plain(n)
      ax, ay = runs[x].amended(n), runs[y].amended(n)
      line = {"pair": f"{x.upper()}{y.upper()}", "sample_id": sid,
              "gene": gene}
      if not px or not py:
        line["status"] = "missing"
      elif runs[x].segment_name(n) != runs[y].segment_name(n):
        line["status"] = "other reference"
      else:
        line["status"] = "compared"
        line.update(tally(compare_segment(px, ax, py, ay)))
        line["n_x"], line["n_y"] = ax.count("N"), ay.count("N")
        line["length"] = line.get("length", 0)
      out.append(line)
  return out


def main():
  jobs = int(sys.argv[2]) if sys.argv[1:2] == ["--jobs"] else 8
  rows = arms.samples()
  with Pool(jobs) as pool:
    lines = [x for part in pool.map(compare_sample, rows) for x in part]
  fields = ["pair", "sample_id", "gene", "status"] + KINDS + ["n_x", "n_y"]
  out = f"{arms.tables_dir()}/pairs.tsv"
  os.makedirs(os.path.dirname(out), exist_ok=True)
  with open(out, "w", newline="") as f:
    w = csv.DictWriter(f, fields, delimiter="\t", restval="")
    w.writeheader()
    w.writerows(lines)
  print(f"{out}: {len(lines)} segments of {len(rows)} samples")


if __name__ == "__main__":
  main()
