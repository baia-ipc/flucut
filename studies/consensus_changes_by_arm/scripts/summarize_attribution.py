#!/usr/bin/env python3
# (c) 2026 Giorgio Gonnella
"""The attributed changes counted: by attribution and kind of change, and
by attribution, segment and gene, over the samples that have all three
tables.

  summarize_attribution.py <attributed_changes.tsv> <arm_only_changes.tsv>
      <out-dir>
"""

import csv
import os
import sys
from collections import Counter


def read(path):
  with open(path, newline="") as handle:
    return list(csv.DictReader(handle, delimiter="\t"))


def count_table(rows, columns, path):
  n = Counter(tuple(r[c] for c in columns) for r in rows)
  samples = {}
  for r in rows:
    samples.setdefault(tuple(r[c] for c in columns), set()).add(r["sample_id"])
  with open(path, "w", newline="") as handle:
    out = csv.writer(handle, delimiter="\t")
    out.writerow(list(columns) + ["changes", "samples"])
    for k in sorted(n):
      out.writerow(list(k) + [n[k], len(samples[k])])


def main():
  attributed, only, out = read(sys.argv[1]), read(sys.argv[2]), sys.argv[3]
  os.makedirs(out, exist_ok=True)
  count_table(attributed, ["attribution", "class", "kind"],
              os.path.join(out, "attribution_by_kind.tsv"))
  count_table(attributed, ["attribution", "gene"],
              os.path.join(out, "attribution_by_gene.tsv"))
  count_table(only, ["arm", "class", "kind"],
              os.path.join(out, "arm_only_by_kind.tsv"))


if __name__ == "__main__":
  main()
