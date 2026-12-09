#!/usr/bin/env python3
# (c) 2026 Giorgio Gonnella
"""Attribute the positions where flucut's default run changes the IRMA
consensus to internal priming and to the cutting of deletion reads.

A position is attributed to an arm if the same change (the segment, the
position in the consensus of the raw reads, the call before and the call
after) is made by the arm. Usage:

  attribute_changes.py --samples <samples.tsv> --pair <pair>
      --internal-priming <arm> --deletion-cutting <arm> [--support <file>]
      --out <dir>

<samples.tsv> has two columns without a header: the sample and
consensus_dir (the directory of the default run's tables; the arms'
tables are in the directories of the same name with the arm in place of
`default`, see arm_dir()). Writes to
<dir>: attributed_changes.tsv (a row for each change of the default run),
arm_only_changes.tsv (the changes of an arm the default run does not make).
priming_arm_here and deletion_arm_here give the change an arm makes at the
same position, if it is another one. <file> (support_changes.py) gives
the positions that become N, which the tables do not list; they are
attributed like the others.
"""

import argparse
import csv
import os
import sys

KEEP = ["sample_id", "segment", "gene", "kind", "class", "pos_before",
        "near_before", "before", "after", "protein", "residue",
        "codon_before", "codon_after", "aa_before", "aa_after", "effect",
        "markers", "internal_site", "cause"]


def arm_dir(path, arm, prefix="flucut-"):
  """The directory of the tables of <arm>: <path> with the directory
  IRMA-flucut-default renamed IRMA-<prefix><arm> (the arms of flucut:
  IRMA-flucut-<arm>; a run of IRMA alone: IRMA-<name>, no prefix)."""
  parts = path.split(os.sep)
  for i, part in enumerate(parts):
    if part == "IRMA-flucut-default":
      parts[i] = "IRMA-" + prefix + arm
      return os.sep.join(parts)
  raise ValueError(f"{path}: no directory IRMA-flucut-default")


def read_changes(directory, pair):
  """The rows of changes.tsv of <directory> of the pair <pair> (none if
  the file is missing)."""
  path = os.path.join(directory, "changes.tsv")
  if not os.path.exists(path):
    return None
  with open(path, newline="") as handle:
    rows = csv.DictReader(handle, delimiter="\t")
    return [r for r in rows if r["pair"] == pair]


def key(row):
  """What identifies a change in the consensus of the raw reads: the
  segment, the position (the one next to it for an insertion), the call
  before and the call after."""
  where = row["pos_before"] or "after" + row["near_before"]
  return (row["sample_id"], row["segment"], where, row["before"],
          row["after"])


def changes_at(rows):
  """The changes of the rows by position: (sample, segment, position) ->
  the changes there as before>after, joined by a comma."""
  at = {}
  for r in rows:
    k = key(r)[:3]
    at.setdefault(k, []).append(f"{r['before']}>{r['after']}")
  return {k: ",".join(v) for k, v in at.items()}


def attribution(in_priming, in_deletions):
  if in_priming and in_deletions:
    return "both"
  if in_priming:
    return "internal priming"
  if in_deletions:
    return "deletion cutting"
  return "neither"


def attribute(default, priming, deletions):
  """The rows of the default run with their attribution, and the changes
  of an arm which the default run does not make."""
  made = {key(r) for r in default}
  p_keys, d_keys = {key(r) for r in priming}, {key(r) for r in deletions}
  p_at, d_at = changes_at(priming), changes_at(deletions)
  rows = []
  for r in default:
    k = key(r)
    rows.append({c: r.get(c, "") for c in KEEP} | {
        "in_priming_arm": "yes" if k in p_keys else "no",
        "in_deletion_arm": "yes" if k in d_keys else "no",
        "priming_arm_here": p_at.get(k[:3], ""),
        "deletion_arm_here": d_at.get(k[:3], ""),
        "attribution": attribution(k in p_keys, k in d_keys)})
  only = []
  for arm, changes in (("internal priming", priming),
                       ("deletion cutting", deletions)):
    only += [{c: r.get(c, "") for c in KEEP} | {"arm": arm}
             for r in changes if key(r) not in made]
  return rows, only


def read_support(path):
  """{(sample, pair): rows} of the positions that become N."""
  out = {}
  if not path:
    return out
  with open(path, newline="") as handle:
    for r in csv.DictReader(handle, delimiter="\t"):
      out.setdefault((r["sample_id"], r["pair"]), []).append(r)
  return out


def read_samples(path):
  """The samples of <path>: two tab-separated columns without a header,
  the sample and the directory of its tables (as run.sh writes them)."""
  with open(path, newline="") as handle:
    return [{"sample": r[0], "consensus_dir": r[1]}
            for r in csv.reader(handle, delimiter="\t") if r]


def write(path, rows, columns):
  with open(path, "w", newline="") as handle:
    out = csv.DictWriter(handle, columns, delimiter="\t")
    out.writeheader()
    out.writerows(rows)


def main():
  ap = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
  ap.add_argument("--samples", required=True)
  ap.add_argument("--pair", required=True)
  ap.add_argument("--internal-priming", required=True)
  ap.add_argument("--deletion-cutting", required=True)
  ap.add_argument("--support", default="")
  ap.add_argument("--out", required=True)
  args = ap.parse_args()
  support = read_support(args.support)
  rows, only, missing = [], [], []
  for s in read_samples(args.samples):
    d = s["consensus_dir"]
    tables = [read_changes(d, args.pair),
              read_changes(arm_dir(d, args.internal_priming),
                           args.internal_priming),
              read_changes(arm_dir(d, args.deletion_cutting),
                           args.deletion_cutting)]
    if any(t is None for t in tables):
      missing.append(s["sample"])
      continue
    pairs = [args.pair, args.internal_priming, args.deletion_cutting]
    tables = [t + support.get((s["sample"], p), [])
              for t, p in zip(tables, pairs)]
    r, o = attribute(*tables)
    rows += r
    only += o
  os.makedirs(args.out, exist_ok=True)
  extra = ["in_priming_arm", "in_deletion_arm", "priming_arm_here",
           "deletion_arm_here", "attribution"]
  write(os.path.join(args.out, "attributed_changes.tsv"), rows, KEEP + extra)
  write(os.path.join(args.out, "arm_only_changes.tsv"), only,
        KEEP + ["arm"])
  write(os.path.join(args.out, "samples_without_tables.tsv"),
        [{"sample": m} for m in missing], ["sample"])
  print(f"{len(rows)} changes of the default run, {len(only)} only of an "
        f"arm, {len(missing)} samples without the three tables",
        file=sys.stderr)


if __name__ == "__main__":
  main()
