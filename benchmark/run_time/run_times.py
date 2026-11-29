#!/usr/bin/env python3
"""
Wall-clock time and peak memory of flucut, of the mapping-based check
(classifier, IRMA comparison, predictions) and of IRMA for each sample,
read from the logs of the processing of the dataset (sample-runner: GNU
time, <log_dir>/<step>.log), and their sums over the samples.

Usage:
    run_times.py <samples.tsv> <out_per_sample.tsv> <out_summary.tsv>

<samples.tsv>: sample and log directory, tab-separated, without a header;
an optional third column names the directory holding irma_no_flucut.log,
for a sample whose IRMA on the raw reads was made elsewhere.
"""

import os
import re
import sys

import pandas as pd


STEPS = {"flucut": "flucut", "classifier": "classifier (mapping)",
         "irma_comparison": "comparison of the IRMA runs",
         "predictions": "comparison of flucut with the mapping",
         "irma_flucut": "IRMA on the reads written by flucut",
         "irma_no_flucut": "IRMA on the raw reads"}
ELAPSED = re.compile(r"Elapsed \(wall clock\) time \(h:mm:ss or m:ss\): "
                     r"([\d:.]+)")
MEMORY = re.compile(r"Maximum resident set size \(kbytes\): (\d+)")


def timed(path: str) -> dict | None:
  """Seconds and peak memory (GB) of the last command timed in a log."""
  if not os.path.exists(path):
    return None
  with open(path, errors="replace") as handle:
    text = handle.read()
  elapsed, memory = ELAPSED.findall(text), MEMORY.findall(text)
  if not elapsed:
    return None
  seconds = 0.0
  for field in elapsed[-1].split(":"):
    seconds = seconds * 60 + float(field)
  return {"seconds": seconds,
          "peak_memory_gb": int(memory[-1]) / 1e6 if memory else None}


def main(samples: str, out: str, out_summary: str) -> None:
  rows = []
  with open(samples) as handle:
    logs = [line.rstrip("\n").split("\t") for line in handle]
  for sample, log_dir, *raw in sorted(logs):
    for step, label in STEPS.items():
      where = raw[0] if raw and step == "irma_no_flucut" else log_dir
      entry = timed(os.path.join(where, f"{step}.log"))
      if entry:
        rows.append({"sample_id": sample, "step": label, **entry})
  table = pd.DataFrame(rows)
  table.to_csv(out, sep="\t", index=False, float_format="%.6g")
  summary = table.groupby("step", sort=False).agg(
      samples=("seconds", "size"), total_hours=("seconds", "sum"),
      median_seconds=("seconds", "median"),
      shortest_seconds=("seconds", "min"),
      longest_seconds=("seconds", "max"),
      highest_peak_memory_gb=("peak_memory_gb", "max")).reset_index()
  summary["total_hours"] /= 3600
  summary.to_csv(out_summary, sep="\t", index=False, float_format="%.4g")
  print(f"run times written to {out} and {out_summary}")


if __name__ == "__main__":
  if len(sys.argv) != 4:
    sys.exit(__doc__)
  main(*sys.argv[1:])
