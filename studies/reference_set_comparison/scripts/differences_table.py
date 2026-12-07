"""What differs between the built-in reference set and each other set, one
row per sample.

Usage:
  python3 differences_table.py <per_sample.tsv>

The first set of per_sample.tsv in each sample (the first row of the
sample) is the one the others are compared with. For each other set X
the columns are prefixed with X_: `compared` (yes where both runs
exist), the subtype and the number of segments found and complete under
X with `_changed` flags, the differences X minus the first set in reads
and bases written, in the reads whose end is unknown and in the number of
internal sites, and the markers whose value changed.

Output (standard output): the table.
"""

import csv
import sys

NA = "NA"
NUMBERS = ["reads_written", "bases_written", "ends_unknown",
           "internal_sites"]
SAME = ["subtype", "segments_found", "segments_complete"]


def number(value):
  try:
    return int(float(value))
  except ValueError:
    return None


def difference(a, b):
  """b minus a, NA if either is not a number"""
  x, y = number(a), number(b)
  return NA if x is None or y is None else y - x


def marker_changes(base, other):
  names = [c for c in base if c.startswith("marker_")]
  return [c[len("marker_"):] for c in names if base[c] != other[c]]


def compare(base, other):
  """the columns of one comparison of two rows (dicts of per_sample.tsv)"""
  ok = base["status"] == "run" and other["status"] == "run"
  out = {"compared": "yes" if ok else "no"}
  for c in SAME:
    out[c] = other[c] if ok else NA
    out[c + "_changed"] = ("yes" if base[c] != other[c] else "no") if ok \
        else NA
  for c in NUMBERS:
    out[c + "_difference"] = difference(base[c], other[c]) if ok else NA
  changed = marker_changes(base, other) if ok else []
  out["marker_changes"] = len(changed) if ok else NA
  out["marker_changes_names"] = ",".join(changed)
  return out


def by_sample(rows):
  groups = {}
  for r in rows:
    groups.setdefault(r["sample"], []).append(r)
  return groups


def table(rows):
  """the header and the rows of the differences"""
  sets = []
  for r in rows:
    if r["reference_set"] not in sets:
      sets.append(r["reference_set"])
  base_set, others = sets[0], sets[1:]
  header = ["dataset", "sample", base_set + "_subtype",
            base_set + "_segments_found", base_set + "_segments_complete"]
  body = []
  for sample, group in by_sample(rows).items():
    sets_of = {r["reference_set"]: r for r in group}
    base = sets_of[base_set]
    line = [base["dataset"], sample, base["subtype"],
            base["segments_found"], base["segments_complete"]]
    for x in others:
      c = compare(base, sets_of[x])
      if len(body) == 0:
        header += [x + "_" + k for k in c]
      line += [str(v) for v in c.values()]
    body.append(line)
  return [header] + body


if __name__ == "__main__":
  with open(sys.argv[1], newline="") as f:
    rows = list(csv.DictReader(f, delimiter="\t"))
  w = csv.writer(sys.stdout, delimiter="\t", lineterminator="\n")
  w.writerows(table(rows))
