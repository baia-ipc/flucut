#!/usr/bin/env python3
# (c) 2026 Giorgio Gonnella
"""Which recurrent junctions of a census the literature table describes.

Input: <census>.junctions.tsv of deletion-reads census, the table of
metadata/genotype_deletions.yaml, and the reference FASTA files the
census used (the type A or B of a reference is read from its
description).

A junction (a row of the census: one sample, one reference, the bases
[left_to, right_from) missing) is described by the table if a record of
its type and segment has min_nt - tolerance <= gap <= max_nt +
tolerance. Natural records only, unless --adapted is given.

Outputs:
  standard output: one line per junction with at least --min-carriers
               carriers: sample, reference, type, segment, left_to,
               right_from, gap, carriers, spanning, share, described (the
               record's lineage, or -)
  <pooled>     (--pooled FILE) the same junctions pooled over the samples
               of one reference (coordinates within --tolerance bases at
               both ends): samples, carrier reads, smallest and largest
               share, described
  standard error: per gap class (<80, >=80), the junctions, samples and
  carrier reads, and how many are described.
The share is reported for the description of the sample only: it does
not decide what a junction is.

Usage: deletion-reads genotype-match <census.junctions.tsv>
           <genotype_deletions.yaml> <references.fasta>...
           [--min-carriers N] [--tolerance N] [--adapted]
"""
import argparse
import csv
import re
import sys
from collections import defaultdict


def read_types(fastas):
  t = {}
  for fn in fastas:
    for line in open(fn):
      if line.startswith(">"):
        acc = line[1:].split()[0]
        t[acc] = "B" if "Influenza B" in line else "A"
  return t


def read_table(fn):
  recs, cur = [], None
  for line in open(fn):
    if line.startswith("#") or not line.strip():
      continue
    m = re.match(r"^\s*(?:- deletion:|(\w+): (.*))$", line.rstrip())
    if line.startswith("- deletion:"):
      cur = {}
      recs.append(cur)
    elif m and m.group(1):
      cur[m.group(1)] = m.group(2)
  return recs


def pool_junctions(rows, tol, fn):
  """Junctions of different samples on one reference whose two ends are
  within tol bases of a more frequent junction are one."""
  rows.sort(key=lambda r: -r[6])
  pools = []
  for r in rows:
    for q in pools:
      if q["key"][:2] == r[:2] and abs(q["key"][3] - r[3]) <= tol \
          and abs(q["key"][4] - r[4]) <= tol:
        break
    else:
      q = {"key": r, "samples": set(), "carriers": 0, "shares": []}
      pools.append(q)
    q["samples"].add(r[8])
    q["carriers"] += r[6]
    q["shares"].append(r[7])
  with open(fn, "w") as f:
    w = csv.writer(f, delimiter="\t", lineterminator="\n")
    w.writerow(["reference", "type", "segment", "left_to", "right_from",
                "gap", "samples", "carriers", "min_share", "max_share",
                "described"])
    for q in sorted(pools, key=lambda q: -q["carriers"]):
      k = q["key"]
      w.writerow([k[0], k[2], k[1], k[3], k[4], k[5], len(q["samples"]),
                  q["carriers"], min(q["shares"]), max(q["shares"]), k[9]])


def main():
  p = argparse.ArgumentParser()
  p.add_argument("junctions")
  p.add_argument("table")
  p.add_argument("references", nargs="+")
  p.add_argument("--min-carriers", type=int, default=5)
  p.add_argument("--tolerance", type=int, default=3)
  p.add_argument("--adapted", action="store_true")
  p.add_argument("--pooled")
  a = p.parse_args()
  types = read_types(a.references)
  recs = [r for r in read_table(a.table)
          if a.adapted or r["origin"] == "natural"]
  out = csv.writer(sys.stdout, delimiter="\t", lineterminator="\n")
  out.writerow(["sample", "reference", "type", "segment", "left_to",
                "right_from", "gap", "carriers", "spanning", "share",
                "described"])
  stat = defaultdict(lambda: [0, set(), 0])
  rows = []
  for r in csv.DictReader(open(a.junctions), delimiter="\t"):
    n = int(r["carriers"])
    if n < a.min_carriers:
      continue
    gap = int(r["gap"])
    t = types.get(r["reference"], "?")
    hit = [x["lineage"] for x in recs
           if x["type"] == t and x["segment"] == r["segment"]
           and int(x["min_nt"]) - a.tolerance <= gap
           <= int(x["max_nt"]) + a.tolerance]
    d = ";".join(hit) if hit else "-"
    out.writerow([r["sample"], r["reference"], t, r["segment"], r["left_to"],
                  r["right_from"], gap, n, r["spanning"], r["share"], d])
    rows.append((r["reference"], r["segment"], t, int(r["left_to"]),
                 int(r["right_from"]), gap, n, float(r["share"]),
                 r["sample"], d))
    for key in (("all", "<80" if gap < 80 else ">=80"),
                ("described", "<80" if gap < 80 else ">=80")):
      if key[0] == "all" or hit:
        s = stat[key]
        s[0] += 1
        s[1].add(r["sample"])
        s[2] += n
  if a.pooled:
    pool_junctions(rows, a.tolerance, a.pooled)
  for (kind, cls), (nj, ns, nr) in sorted(stat.items()):
    print(f"# {kind} gap {cls}: junctions {nj}, samples {len(ns)}, "
          f"carrier reads {nr}", file=sys.stderr)


main()
