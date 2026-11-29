#!/usr/bin/env python3
"""The samples of the dataset and the paths of their inputs.

Usage: junction_samples.py OUT

Reads the dataset file of the environment variable DATASET and writes
OUT, sorted by sample: sample_id, run, barcode, isolate (the isolates of
the sample in the dataset's isolates table, sorted, comma-separated;
empty without one), mixed_with, posthoc_dir, irma_dir and references
(the reference set the mapping check mapped the sample to, from its
posthoc_summary.json).
"""
import json
import os
import sys

import pandas as pd

from studylib.dataset import Dataset


def references(posthoc_dir: str) -> str:
  with open(os.path.join(posthoc_dir, "posthoc_summary.json")) as f:
    return json.load(f)["inputs"]["references"]


def main(out: str) -> None:
  ds = Dataset(os.environ["DATASET"])
  isolates: dict[str, set[str]] = {}
  for row in ds.isolates:
    # an isolate is named by the first field of its name (its identifier)
    isolates.setdefault(row["sample"], set()).add(
        row["isolate"].split("|")[0])
  rows = []
  for s in ds.samples:
    for path in (os.path.join(s["posthoc_dir"], "reads.tsv.gz"),
                 s["irma_dir"]):
      if not os.path.exists(path):
        sys.exit(f"{s['sample']}: missing {path}")
    rows.append({"sample_id": s["sample"], "run": s.get("run", ""),
                 "barcode": s.get("barcode", ""),
                 "isolate": ",".join(sorted(isolates.get(s["sample"], ()))),
                 "mixed_with": s.get("mixed_with", ""),
                 "posthoc_dir": s["posthoc_dir"], "irma_dir": s["irma_dir"],
                 "references": references(s["posthoc_dir"])})
  for r in rows:
    if not os.path.exists(r["references"]):
      sys.exit(f"{r['sample_id']}: no reference set {r['references']}")
    # a sample without a run is a run of its own
    r["run"] = r["run"] or r["sample_id"]
  df = pd.DataFrame(rows).sort_values("sample_id")
  df.to_csv(out, sep="\t", index=False)
  print(f"{len(df)} samples, {df['run'].nunique()} runs, "
        f"{df['isolate'].nunique()} isolate sets")


if __name__ == "__main__":
  if len(sys.argv) != 2:
    sys.exit(__doc__)
  main(sys.argv[1])
