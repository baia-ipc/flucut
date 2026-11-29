#!/usr/bin/env python3
"""The cleavage-site part of a flucut summary, kept for one sample.

flucut writes a whole summary of the run; only what it reports about the
cleavage site is kept, with the subtype and the reference it chose and
the reads it wrote, so that the trimmed reads and the reports can go.

Usage:
    site_json.py <flucut_summary.json> <out.json>
"""

import json
import os
import sys


def site_of(summary: dict) -> dict:
  whole = summary["all"]
  sample = whole.get("sample") or {}
  return {"cleavage_site": whole.get("cleavage_site"),
          "subtype": sample.get("subtype"),
          "reference": sample.get("reference"),
          "reads_written": whole["reads"]["written"]}


def main() -> None:
  summary_path, out_path = sys.argv[1:3]
  with open(summary_path) as f:
    kept = site_of(json.load(f))
  with open(out_path + ".tmp", "w") as f:
    json.dump(kept, f, indent=1, sort_keys=True)
  os.replace(out_path + ".tmp", out_path)


if __name__ == "__main__":
  main()
