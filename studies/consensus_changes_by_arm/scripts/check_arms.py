#!/usr/bin/env python3
# (c) 2026 Giorgio Gonnella
"""For a few samples, which of flucut's other changes reproduce each
change of the default run, and what IRMA changes without any.

  check_arms.py --samples <samples.tsv> --pair <pair> --control <arm>
      --rerun <name> --arms <arm> ... --out <dir>

Besides the arms of attribute_changes.py, the samples have the arms that
each do one other thing flucut's default run does (removing the tails,
cutting chimeras, removing adapters, dropping short reads) and the control
arm, which does none of them: it still shortens a few reads, so its changes
are not all IRMA's own. The changes IRMA makes by itself are those of a
second IRMA run on the raw reads (`rerun`, the tables in the directory
IRMA-<name> of the same name, the pair named <name>).
<samples.tsv> is as for attribute_changes.py; the samples without the
control arm are left out. Writes to <dir>:
check_by_change.tsv (each change of the default run and the arms that
make it), check_by_sample.tsv (per sample the changes of the default run,
those each arm makes, those no arm makes, and those of the control).
"""

import argparse
import csv
import os
import sys

from attribute_changes import (KEEP, arm_dir, key, read_changes,
                               read_samples, write)


RERUN = "rerun"


def main():
  ap = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
  ap.add_argument("--samples", required=True)
  ap.add_argument("--pair", required=True)
  ap.add_argument("--control", required=True)
  ap.add_argument("--rerun", required=True)
  ap.add_argument("--arms", nargs="+", required=True)
  ap.add_argument("--out", required=True)
  args = ap.parse_args()
  by_change, by_sample = [], []
  for s in read_samples(args.samples):
    d = s["consensus_dir"]
    if read_changes(arm_dir(d, args.control), args.control) is None:
      continue      # a sample the checks were not made on
    default = read_changes(d, args.pair)
    arms = {a: read_changes(arm_dir(d, a), a)
            for a in [args.control] + args.arms}
    arms[RERUN] = read_changes(arm_dir(d, args.rerun, ""), args.rerun)
    if default is None or any(t is None for t in arms.values()):
      print(f"{s['sample']}: a table is missing", file=sys.stderr)
      continue
    made = {a: {key(r) for r in t} for a, t in arms.items()}
    none = 0
    for r in default:
      yes = [a for a in args.arms if key(r) in made[a]]
      none += not yes
      by_change.append({c: r.get(c, "") for c in KEEP} | {
          "arms": ",".join(yes),
          "in_control": "yes" if key(r) in made[args.control] else "no",
          "in_rerun": "yes" if key(r) in made[RERUN] else "no"})
    row = {"sample": s["sample"], "default_changes": len(default)}
    row |= {a: sum(key(r) in made[a] for r in default) for a in args.arms}
    row |= {"in_no_arm": none,
            "control_changes": len(arms[args.control]),
            "control_changes_also_in_default":
                sum(key(r) in made[args.control] for r in default),
            "rerun_changes": len(arms[RERUN]),
            "rerun_changes_also_in_default":
                sum(key(r) in made[RERUN] for r in default)}
    by_sample.append(row)
  os.makedirs(args.out, exist_ok=True)
  write(os.path.join(args.out, "check_by_change.tsv"), by_change,
        KEEP + ["arms", "in_control", "in_rerun"])
  columns = (["sample", "default_changes"] + args.arms
             + ["in_no_arm", "control_changes",
                "control_changes_also_in_default", "rerun_changes",
                "rerun_changes_also_in_default"])
  write(os.path.join(args.out, "check_by_sample.tsv"), by_sample, columns)


if __name__ == "__main__":
  main()
