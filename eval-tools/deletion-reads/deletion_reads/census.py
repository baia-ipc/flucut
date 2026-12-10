#!/usr/bin/env python3
# (c) 2026 Giorgio Gonnella
"""The junctions flucut finds in real reads when it searches every read
at least 15 bases shorter than the distance between its ends, by
segment, by sample, and how many reads each rule for deletion reads
would move.

Input: the output of run-diagnostics.sh, one directory per sample
(junctions.tsv.gz, flucut_summary.json).

A junction is clean if the two flanks differ from the reference in at
most --max-differences of their bases. Within a sample and reference,
clean junctions of at least --min-gap bases whose two ends are both
within --tolerance bases of a more frequent one are one junction (the
most frequent gives the coordinates). Its carriers are its reads; the
reads spanning it are the 5' terminal reads over its left end (flucut's
depth of terminal reads there, which counts the carriers flucut wrote as
5' terminal reads) and its carriers that flucut wrote as deletion reads.

Outputs:
  <out>.gaps.tsv       segment, gap class, reads searched, of which clean
                       (pooled over the samples)
  <out>.junctions.tsv  sample, reference, segment, left_to, right_from
                       (the bases [left_to, right_from) are missing, 0-based),
                       gap, carriers, carriers written as 5' terminal reads,
                       as deletion reads, spanning reads, share of the
                       spanning reads that carry it; junctions with at least
                       --min-carriers reads
  <out>.rules.tsv      sample, error rate measured by flucut, rule, reads
                       written as deletion reads today, reads added, of
                       which in a junction carried by at least --genotype-share
                       of its spanning reads, by segment

A rule is F:G (the search floor and the gap, see deletion-reads score-rules; the
flanks at most --max-differences).

Usage:
  deletion-reads census <diagnostics dir> <samples.tsv> <out> <references>...
      [--rules LIST] [--min-gap N] [--tolerance N] [--min-carriers N]
      [--max-differences X] [--genotype-share X]
"""

import argparse
import bisect
import csv
import gzip
import json
import os
import re
import sys
from collections import Counter, defaultdict

sys.path.insert(0, os.path.join(
    os.path.dirname(os.path.abspath(__file__)), "..", "..",
    "predictions-eval"))
from predictions_eval.flucut_names import (CT_DELETION,  # noqa: E402
                                           CT_TERMINAL_5P, present_name)

SEGMENTS = {1: "PB2", 2: "PB1", 3: "PA", 4: "HA", 5: "NP", 6: "NA",
            7: "M", 8: "NS"}
GAP_CLASSES = [0, 5, 10, 15, 20, 25, 30, 40, 50, 60, 70, 80, 90, 100, 150,
               200, 300, 500, 1000]


def segments_of(paths):
  out = {}
  for path in paths:
    with open(path) as f:
      for line in f:
        if line.startswith(">"):
          m = re.search(r"segment (\d)", line)
          out[line[1:].split()[0]] = SEGMENTS[int(m.group(1))] if m else "?"
  return out


def gap_class(gap):
  i = bisect.bisect_right(GAP_CLASSES, gap) - 1
  if i < 0:
    return "<0"
  if i == len(GAP_CLASSES) - 1:
    return f">={GAP_CLASSES[-1]}"
  return f"{GAP_CLASSES[i]}-{GAP_CLASSES[i + 1] - 1}"


def cluster(junctions, tolerance):
  """Group (left_to, right_from) pairs: each, from the most frequent on,
  joins the first more frequent one whose two ends are both within
  <tolerance>. Returns {pair: representative}."""
  counts = Counter(junctions)
  reps = []
  rep_of = {}
  for pair, _ in counts.most_common():
    for r in reps:
      if abs(r[0] - pair[0]) <= tolerance and abs(r[1] - pair[1]) <= tolerance:
        rep_of[pair] = r
        break
    else:
      reps.append(pair)
      rep_of[pair] = pair
  return rep_of


def terminal_depth(summary, reference, position):
  """flucut's depth of terminal reads at the sampled position nearest to
  <position> of <reference>."""
  for c in summary["all"]["coverage"]:
    if c["reference"] == reference:
      pos = c["positions"]
      i = min(range(len(pos)), key=lambda k: abs(pos[k] - position))
      d = c["depth"]
      return sum(d.get(k, [0] * len(pos))[i]
                 for k in ("terminal_plus", "terminal_minus"))
  return 0


def main():
  p = argparse.ArgumentParser()
  p.add_argument("diagnostics")
  p.add_argument("samples")
  p.add_argument("out")
  p.add_argument("references", nargs="+")
  p.add_argument("--rules", default="15:15,30:30,40:40,50:50,60:60,"
                                    "60:70,70:70,80:80,100:100")
  p.add_argument("--min-gap", type=int, default=15)
  p.add_argument("--tolerance", type=int, default=5)
  p.add_argument("--min-carriers", type=int, default=5)
  p.add_argument("--max-differences", type=float, default=0.3)
  p.add_argument("--genotype-share", type=float, default=0.5)
  a = p.parse_args()
  rules = [tuple(int(x) for x in r.split(":")) for r in a.rules.split(",")]
  segment_of = segments_of(a.references)
  with open(a.samples) as f:
    samples = [r["sample"] for r in csv.DictReader(f, delimiter="\t")]
  gaps = Counter()
  jout = open(a.out + ".junctions.tsv", "w")
  jout.write("sample\treference\tsegment\tleft_to\tright_from\tgap\tcarriers"
             "\tcarriers_full\tcarriers_deletion\tspanning\tshare\n")
  rout = open(a.out + ".rules.tsv", "w")
  rout.write("sample\terror_rate\trule\tsegment\tdeletion_today\tadded"
             "\tadded_in_genotype_junctions\n")
  for sample in samples:
    d = f"{a.diagnostics}/{sample}"
    with open(d + "/flucut_summary.json") as f:
      summary = json.load(f)
    error_rate = summary["settings"]["max_errors"].get("error_rate", "")
    rows = []
    deletion_today = Counter()
    with gzip.open(d + "/junctions.tsv.gz", "rt") as f:
      for r in csv.DictReader(f, delimiter="\t"):
        seg = segment_of.get(r["reference"], "?")
        gap, aligned = int(r["gap"]), int(r["aligned"])
        clean = aligned > 0 and int(r["differences"]) <= \
            a.max_differences * aligned
        gaps[seg, gap_class(gap), "searched"] += 1
        gaps[seg, gap_class(gap), "clean"] += clean
        shortfall = int(r["distance"]) - int(r["template_len"])
        category = present_name(r["category"])
        rows.append((r["reference"], seg, category, shortfall, gap,
                     clean, int(r["left_to"]), int(r["right_from"])))
        if category == CT_DELETION:
          deletion_today[seg] += 1
    # the junctions of the sample
    by_ref = defaultdict(list)
    for ref, seg, cat, shortfall, gap, clean, lt, rf in rows:
      if clean and gap >= a.min_gap:
        by_ref[ref].append((lt, rf, cat))
    genotype = set()
    rep_index = {}
    for ref, items in by_ref.items():
      rep_of = cluster([(lt, rf) for lt, rf, _ in items], a.tolerance)
      rep_index[ref] = rep_of
      carriers = Counter()
      for lt, rf, cat in items:
        carriers[rep_of[(lt, rf)], cat] += 1
      for rep in sorted(set(rep_of.values())):
        n_full = carriers[rep, CT_TERMINAL_5P]
        n_del = carriers[rep, CT_DELETION]
        n = sum(v for (r2, _), v in carriers.items() if r2 == rep)
        spanning = terminal_depth(summary, ref, rep[0]) + n_del
        share = n / spanning if spanning else 0.0
        if share >= a.genotype_share:
          genotype.add((ref, rep))
        if n >= a.min_carriers:
          jout.write(f"{sample}\t{ref}\t{segment_of.get(ref, '?')}\t{rep[0]}"
                     f"\t{rep[1]}\t{rep[1] - rep[0]}\t{n}\t{n_full}\t{n_del}"
                     f"\t{spanning}\t{min(share, 9.99):.4f}\n")
    # the rules
    for rule in rules:
      floor, min_gap = rule
      added, added_genotype = Counter(), Counter()
      for ref, seg, cat, shortfall, gap, clean, lt, rf in rows:
        if cat == CT_DELETION or not clean or shortfall < floor or \
            gap < min_gap:
          continue
        added[seg] += 1
        rep = rep_index.get(ref, {}).get((lt, rf))
        if rep is not None and (ref, rep) in genotype:
          added_genotype[seg] += 1
      for seg in SEGMENTS.values():
        if deletion_today[seg] or added[seg]:
          rout.write(f"{sample}\t{error_rate}\t{floor}:{min_gap}\t{seg}"
                     f"\t{deletion_today[seg]}\t{added[seg]}"
                     f"\t{added_genotype[seg]}\n")
  jout.close()
  rout.close()
  with open(a.out + ".gaps.tsv", "w") as f:
    f.write("segment\tgap\tsearched\tclean\n")
    order = {c: i for i, c in enumerate(gap_class(g) for g in
                                        [-1] + GAP_CLASSES)}
    keys = sorted({(s, g) for s, g, _ in gaps},
                  key=lambda k: (list(SEGMENTS.values()).index(k[0])
                                 if k[0] in SEGMENTS.values() else 99,
                                 order.get(k[1], 99)))
    for s, g in keys:
      f.write(f"{s}\t{g}\t{gaps[s, g, 'searched']}\t{gaps[s, g, 'clean']}\n")


if __name__ == "__main__":
  main()
