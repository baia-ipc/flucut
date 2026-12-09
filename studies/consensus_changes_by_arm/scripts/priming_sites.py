#!/usr/bin/env python3
# (c) 2026 Giorgio Gonnella
"""The internal priming sites and the depth by read origin that flucut
reports in the run that only removes the internal primers (the arm), for
each sample.

  priming_sites.py --samples <samples.tsv> --arm <arm> --out <dir>

<samples.tsv>: sample and flucut_dir (the output of the default run, in a
directory flucut-default; the arm's is beside it, flucut-<arm>). Writes to
<dir>:

  priming_sites.tsv   a row for each site a sample reports on the reference
                      flucut chose for a segment: gene, reference,
                      end (5' or 3'), primer, position (the first base
                      after the primer) and the reads that start there
  priming_depth.tsv   a row for each sample and segment: the mean depth of
                      its reference and the share of it that comes from
                      reads primed internally, at either end

Both come from the summary flucut writes (flucut_summary.json); nothing is
mapped or computed again.
"""

import argparse
import csv
import json
import os
import sys

ENDS = {"left": "5'", "right": "3'"}
INTERNAL = ("internal_5p", "internal_3p")   # the start of the cover classes


def arm_flucut_dir(path, arm):
  """The directory of the arm's run: <path> with the directory
  flucut-default renamed flucut-<arm>."""
  parts = path.split(os.sep)
  for i, part in enumerate(parts):
    if part == "flucut-default":
      parts[i] = "flucut-" + arm
      return os.sep.join(parts)
  raise ValueError(f"{path}: no directory flucut-default")


def read_samples(path):
  with open(path, newline="") as handle:
    return [r for r in csv.reader(handle, delimiter="\t") if r]


def chosen_references(summary):
  """The reference flucut placed the reads of each segment on."""
  return {s["reference"] for s in summary["all"]["sample"]["segments"]
          if s.get("reference")}


def sites_of(sample, summary):
  genes = {s["name"]: s["gene"] for s in summary["references"]["sequences"]}
  chosen = chosen_references(summary)
  return [{"sample_id": sample, "gene": genes.get(s["reference"], ""),
           "reference": s["reference"], "end": ENDS[s["end"]],
           "primer": s["primer"], "position": s["position"],
           "reads": s["reads"]}
          for s in summary["all"].get("internal_sites", [])
          if s["reference"] in chosen]


def depth_of(sample, summary, origins=INTERNAL):
  genes = {s["name"]: s["gene"] for s in summary["references"]["sequences"]}
  chosen = chosen_references(summary)
  rows = []
  for cover in summary["all"].get("coverage", []):
    if cover["reference"] not in chosen:
      continue
    columns = list(zip(*cover["depth"].values()))
    if not columns:
      continue
    total = [sum(c) for c in columns]
    internal = [sum(d for k, d in zip(cover["depth"], c)
                    if k.startswith(origins)) for c in columns]
    mean = sum(total) / len(total)
    rows.append({"sample_id": sample, "gene": genes.get(cover["reference"], ""),
                 "reference": cover["reference"], "mean_depth": mean,
                 "internal_share": sum(internal) / sum(total)
                 if sum(total) else 0.0})
  return rows


def write(path, rows, columns):
  with open(path, "w", newline="") as handle:
    out = csv.DictWriter(handle, columns, delimiter="\t")
    out.writeheader()
    out.writerows(rows)


def main():
  ap = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
  ap.add_argument("--samples", required=True)
  ap.add_argument("--arm", required=True)
  ap.add_argument("--out", required=True)
  args = ap.parse_args()
  sites, depth, missing = [], [], 0
  for sample, flucut_dir in read_samples(args.samples):
    path = os.path.join(arm_flucut_dir(flucut_dir, args.arm),
                        "flucut_summary.json")
    if not os.path.exists(path):
      missing += 1
      continue
    with open(path) as handle:
      summary = json.load(handle)
    sites += sites_of(sample, summary)
    depth += depth_of(sample, summary)
  os.makedirs(args.out, exist_ok=True)
  write(os.path.join(args.out, "priming_sites.tsv"), sites,
        ["sample_id", "gene", "reference", "end", "primer", "position",
         "reads"])
  write(os.path.join(args.out, "priming_depth.tsv"), depth,
        ["sample_id", "gene", "reference", "mean_depth", "internal_share"])
  print(f"{len(sites)} sites, {len(depth)} segments, {missing} samples "
        "without the summary", file=sys.stderr)


if __name__ == "__main__":
  main()
