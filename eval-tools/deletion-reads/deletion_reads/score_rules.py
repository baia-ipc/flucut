#!/usr/bin/env python3
# (c) 2026 Giorgio Gonnella
"""The class flucut gives each simulated read, against its true origin,
today and under other rules for deletion reads.

Each sample is a directory written by classify-reads.sh (classes.tsv.gz:
flucut's category of each read written; junctions.tsv.gz: the junction
search of every read at least 15 bases shorter than the distance between
its ends) and the truth of the simulator (truth.tsv.gz). The origin of a
read is the prefix of its name (full_: the complete genome, di_: the
genome with an internal deletion); its kind is that of the simulator
(full: a whole amplicon, broken, dimer, ...).

A rule is F:G:T. A read is a deletion read under it if flucut wrote it as
one, or if its template is at least F bases shorter than the distance
between its ends (the search is run), the junction found leaves at least
G bases of the reference out, and the two flanks differ from the
reference in at most T of their bases. "present" is flucut as it is. A
rule can only add deletion reads: flucut's own deletion reads (the
junction located with 100 bases or more, or a template shorter than the
distance by more than max(100, distance / 10)) stay deletion reads.

Outputs:
  <out>.classes.tsv   the columns of <samples.tsv> but dir and truth, then
                      rule, origin, kind, segment, category, reads
  <out>.features.tsv  (--features) one row per read searched: the columns
                      of <samples.tsv> but dir and truth, read, origin,
                      kind, segment, category, shortfall, gap,
                      differences, aligned

Usage:
  deletion-reads score-rules <samples.tsv> <out> [--rules LIST] [--features]

<samples.tsv>: sample, dir, truth, and any other columns (genome,
deletion length, error rate, mixture...), copied to the outputs.
"""

import argparse
import csv
import gzip
import os
import re
import sys
from collections import Counter

sys.path.insert(0, os.path.join(
    os.path.dirname(os.path.abspath(__file__)), "..", "..",
    "predictions-eval"))
from predictions_eval.flucut_names import (CT_DELETION,  # noqa: E402
                                           present_name)

SEGMENTS = {"1": "PB2", "2": "PB1", "3": "PA", "4": "HA", "5": "NP",
            "6": "NA", "7": "M", "8": "NS"}


def segment_name(record):
  m = re.search(r"seg(\d)", record)
  return SEGMENTS.get(m.group(1), record) if m else record


def read_tsv(path):
  with gzip.open(path, "rt") as f:
    yield from csv.DictReader(f, delimiter="\t")


def parse_rule(text):
  if text == "present":
    return None
  f, g, t = text.split(":")
  return int(f), int(g), float(t)


def accepted(rule, j):
  """Whether the junction search <j> (a row of junctions.tsv.gz) makes
  the read a deletion read under <rule>."""
  floor, gap, share = rule
  aligned = int(j["aligned"])
  return (int(j["distance"]) - int(j["template_len"]) >= floor and
          aligned > 0 and int(j["gap"]) >= gap and
          int(j["differences"]) <= share * aligned)


def main():
  p = argparse.ArgumentParser()
  p.add_argument("samples")
  p.add_argument("out")
  p.add_argument("--rules", default="present")
  p.add_argument("--features", action="store_true")
  a = p.parse_args()
  rules = [(r, parse_rule(r)) for r in a.rules.split(",")]
  with open(a.samples) as f:
    samples = list(csv.DictReader(f, delimiter="\t"))
  meta = [c for c in samples[0] if c not in ("dir", "truth")]
  classes_out = open(a.out + ".classes.tsv", "w")
  classes_out.write("\t".join(meta + ["rule", "origin", "kind", "segment",
                                      "category", "reads"]) + "\n")
  features_out = None
  if a.features:
    features_out = open(a.out + ".features.tsv", "w")
    features_out.write("\t".join(meta + [
        "read", "origin", "kind", "segment", "category", "shortfall", "gap",
        "differences", "aligned"]) + "\n")
  for s in samples:
    values = [s[c] for c in meta]
    truth = {r["read"]: (segment_name(r["segment"]), r["kind"])
             for r in read_tsv(s["truth"])}
    category = {}
    for r in read_tsv(s["dir"] + "/classes.tsv.gz"):
      category.setdefault(r["read"], present_name(r["category"]))
    junction = {}
    for r in read_tsv(s["dir"] + "/junctions.tsv.gz"):
      if r["part"] == "1":
        junction.setdefault(r["read"], r)
    for name, rule in rules:
      counts = Counter()
      for read, (segment, kind) in truth.items():
        c = category.get(read, "not_written")
        if rule is not None and c != CT_DELETION:
          j = junction.get(read)
          if j is not None and accepted(rule, j):
            c = CT_DELETION
        counts[read.split("_")[0], kind, segment, c] += 1
      for key, n in sorted(counts.items()):
        classes_out.write("\t".join(values + [name] + list(key) +
                                    [str(n)]) + "\n")
    if features_out is not None:
      for read, j in junction.items():
        segment, kind = truth.get(read, ("?", "?"))
        features_out.write("\t".join(values + [
            read, read.split("_")[0], kind, segment,
            category.get(read, "not_written"),
            str(int(j["distance"]) - int(j["template_len"])), j["gap"],
            j["differences"], j["aligned"]]) + "\n")
  classes_out.close()
  if features_out is not None:
    features_out.close()


if __name__ == "__main__":
  sys.exit(main())
