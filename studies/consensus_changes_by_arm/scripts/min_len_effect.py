#!/usr/bin/env python3
# (c) 2026 Giorgio Gonnella
"""How the minimum read length of IRMA changes the consensus of the cut reads.

  min_len_effect.py --samples <irma_runs.tsv> --positions <error_positions.tsv>
      --samples-list <sample>... --min-lens 150 50 10 --out <table.tsv>

For each sample, the consensus of the IRMA run of the reads of the
deletions-only arm is compared with that of the raw reads at every minimum read
length (the arm flucut-deletions-only is IRMA at its default of 150;
flucut-deletions-only-min-len-<n> is the same reads at n). A changed position
is a column that differs between the two consensus sequences (the rule of
the tables of changes); it is listed under the class that error_positions.tsv
gives it at the default length.

Writes one row for each sample, segment-pooled, minimum read length and class:
changed (positions changed at that length), unchanged (positions of the
class at the default length that are no longer changed), new (positions
changed at that length that are not changed at the default length).
"""

import argparse
import csv
import os
import sys
from collections import Counter, defaultdict

HERE = os.path.dirname(os.path.abspath(__file__))
STUDIES = os.path.join(HERE, "..", "..")
sys.path[:0] = [os.path.join(STUDIES, "..", "eval-tools", "sample-runner"),
                os.path.join(STUDIES, "consensus_by_deletion_handling",
                             "scripts"), HERE]

import deletion_events as de  # noqa: E402
from sample_runner import consensus_pairs as cp  # noqa: E402

DEFAULT = 150


def arm_dir(irma_default, min_len):
  name = "flucut-deletions-only" + ("" if min_len == DEFAULT
                                    else f"-min-len-{min_len}")
  return irma_default.replace("flucut-default", name)


def changed_positions(raw, other):
  """{(segment, position): the character of the other run} for the columns
  of the consensus of the raw run that change in the other run."""
  out = {}
  for n, gene, virus, (pa, am_a), (pb, am_b), agree in de.segments(raw,
                                                                   other):
    diffs = cp.compare_segment(pa, am_a, pb, am_b)
    # the changes of the tables, and the positions that become N
    kept = de.supported(diffs, *agree) + [d for d in diffs
                                          if d["kind"] == "support_lost"]
    for d in kept:
      p = d["pos_a"]  # a column that the raw consensus has
      if p and d["kind"] not in ("length", "long_indel"):
        out[(str(n), int(p))] = d["amended_b"]
  return out


def main():
  ap = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
  ap.add_argument("--samples", required=True)
  ap.add_argument("--positions", required=True)
  ap.add_argument("--part-depth", help="part_depth.tsv: splits the class "
                  "short parts and clipping into its two causes")
  ap.add_argument("--sample-list", nargs="+", required=True)
  ap.add_argument("--min-lens", nargs="+", type=int, required=True)
  ap.add_argument("--out", required=True)
  args = ap.parse_args()
  runs = {r[0]: r for r in csv.reader(open(args.samples), delimiter="\t")}
  depth = {}
  if args.part_depth:
    for r in csv.DictReader(open(args.part_depth), delimiter="\t"):
      depth[(r["sample_id"], r["segment"], r["position"])] = r
  cls = defaultdict(dict)
  for r in csv.DictReader(open(args.positions), delimiter="\t"):
    if r["position"]:
      kind = r["error"]
      if kind == "short parts and clipping" and args.part_depth:
        d = depth.get((r["sample_id"], r["segment"], r["position"]))
        # clipping where the reads of short parts alone leave enough reads
        kind += (": clipping" if d and d["floor"] != "" and
                 int(d["raw"]) - int(d["short_part"]) >= int(d["floor"])
                 else ": short parts")
      cls[r["sample_id"]][(r["segment"], int(r["position"]))] = kind
  rows = []
  for sample in args.sample_list:
    raw, default = runs[sample][1], runs[sample][2]
    base = changed_positions(raw, arm_dir(default, DEFAULT))
    for min_len in args.min_lens:
      here = changed_positions(raw, arm_dir(default, min_len))
      kinds = Counter(cls[sample].get(k, "not listed") for k in here)
      lost = Counter(cls[sample].get(k, "not listed") for k in base
                     if k not in here)
      new = Counter(cls[sample].get(k, "new") for k in here if k not in base)
      known = Counter(cls[sample].get(k, "not listed") for k in base)
      for kind in sorted(set(known) | set(kinds) | set(new)):
        rows.append([sample, min_len, kind, known[kind], kinds[kind],
                     lost[kind], new[kind]])
  with open(args.out, "w", newline="") as handle:
    w = csv.writer(handle, delimiter="\t")
    w.writerow(["sample_id", "min_len", "class", "changed_default",
                "changed", "no_longer_changed", "new"])
    w.writerows(rows)


if __name__ == "__main__":
  main()
