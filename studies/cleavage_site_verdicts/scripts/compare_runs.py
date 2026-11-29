#!/usr/bin/env python3
"""What two runs of this evaluation reported about the same samples.

Used to establish whether a change in the program moves any sample, so
that a number is remeasured only when it has to be. Both directories are
output directories of this evaluation, holding
results/sites/<sample>/cleavage_site.json.

Usage:
    compare_runs.py <one output dir> <another output dir> [<out.tsv>]
"""

import glob
import json
import os
import sys

from studylib.tables import write_tsv

# a difference in any of these changes what the evaluation reports
WATCHED = ["verdict", "reads", "support", "control_support", "protein",
           "motif", "reads_as", "multibasic_share", "fusion_peptide",
           "control_reads", "disagrees_with_reference", "supported_sites"]


def sites_of(out_dir: str) -> dict:
  base = os.path.join(out_dir, "results", "sites")
  found = {}
  pattern = os.path.join(base, "**", "cleavage_site.json")
  for path in sorted(glob.glob(pattern, recursive=True)):
    sample = os.path.relpath(os.path.dirname(path), base)
    with open(path) as f:
      found[sample] = json.load(f).get("cleavage_site") or {}
  return found


def main() -> None:
  if len(sys.argv) < 3:
    sys.exit(__doc__)
  one, other = sites_of(sys.argv[1]), sites_of(sys.argv[2])
  out = sys.argv[3] if len(sys.argv) > 3 else "site_differences.tsv"
  for sample in sorted(set(one) - set(other)):
    print(f"only in {sys.argv[1]}: {sample}")
  for sample in sorted(set(other) - set(one)):
    print(f"only in {sys.argv[2]}: {sample}")

  rows = []
  for sample in sorted(set(one) & set(other)):
    for field in WATCHED:
      first, second = one[sample].get(field), other[sample].get(field)
      if first != second:
        rows.append({"sample": sample, "field": field,
                     "first": "" if first is None else first,
                     "second": "" if second is None else second})
  rows.sort(key=lambda r: (r["sample"], r["field"]))
  write_tsv(out, rows, ["sample", "field", "first", "second"])

  shared = len(set(one) & set(other))
  moved = len({r["sample"] for r in rows})
  print(f"{shared} samples in both runs, {moved} in which any of "
        f"{len(WATCHED)} reported fields differs, {len(rows)} differing "
        f"fields in all")
  by_field = {}
  for row in rows:
    by_field[row["field"]] = by_field.get(row["field"], 0) + 1
  for field in sorted(by_field):
    print(f"  {by_field[field]:3d}  {field}")


if __name__ == "__main__":
  main()
