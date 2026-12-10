#!/usr/bin/env python3
# (c) 2026 Giorgio Gonnella
"""The errors of error_types.py counted, for the text and the tables.

  error_counts.py --dir <dir>

Reads error_positions.tsv, error_events.tsv and error_samples.tsv of <dir>
and writes there:

  errors_by_kind.tsv     changed positions by group, kind of error and what
                         the consensus of the raw reads has (base, ambiguity
                         code or N): positions, segments, samples
  errors_by_effect.tsv   the insertions and deletions by group, kind of
                         error, which consensus has the bases, length class,
                         frame, stop codon and whether the reading frame of
                         the cut consensus is the main protein (complete):
                         events, and the median residues of the protein
                         before and after
  errors_by_residue.tsv  by group and kind of error: the changed positions by
                         what they do to the residue (the `effect` of the
                         table of changes), with the codons they lie in
  errors_by_gene.tsv     by group, gene and kind of error: positions, events,
                         segments, samples
  errors_by_subtype.tsv  by group and subtype: the samples, and those with
                         each kind of error
"""

import argparse
import csv
import os
import statistics
from collections import Counter, defaultdict

from count_events import length_class
from arm_tables import write


def tsv(path):
  with open(path, newline="") as handle:
    return list(csv.DictReader(handle, delimiter="\t"))


def tally(rows, keys):
  """Counts, segments and samples of <rows> for each value of <keys>."""
  n, seg, smp = Counter(), defaultdict(set), defaultdict(set)
  for r in rows:
    k = tuple(r[c] for c in keys)
    n[k] += 1
    seg[k].add((r["sample_id"], r["segment"]))
    smp[k].add(r["sample_id"])
  return {k: (n[k], len(seg[k]), len(smp[k])) for k in n}


def by_kind(positions):
  t = tally(positions, ["group", "error", "class_name"])
  return [dict(zip(["group", "error", "class_name"], k)) |
          dict(zip(["positions", "segments", "samples"], v))
          for k, v in sorted(t.items())]


def by_residue(positions):
  t = tally(positions, ["group", "error", "effect"])
  codons = defaultdict(set)
  for r in positions:
    if r["residue"] != "":
      codons[(r["group"], r["error"], r["effect"])].add(
          (r["sample_id"], r["segment"], r["residue"]))
  return [dict(zip(["group", "error", "effect"], k)) |
          dict(zip(["positions", "segments", "samples"], v)) |
          {"codons": len(codons[k])}
          for k, v in sorted(t.items())]


def by_effect(events):
  groups = defaultdict(list)
  for e in events:
    n = int(e["length"])
    side = "raw lacks" if e["side"] == "arm" else "raw has"
    groups[(e["group"], e["error"], side,
            "10 or more" if n >= 10 else "1-9",
            e["frame"], e["stop"], e["cut_frame"])].append(e)
  out = []
  for k, es in sorted(groups.items()):
    med = lambda c: statistics.median(
        [int(e[c]) for e in es if e[c] != ""]) if any(
        e[c] != "" for e in es) else ""
    out.append(dict(zip(["group", "error", "which consensus has the bases",
                         "length", "frame", "stop",
                         "reading frame of the cut consensus"], k)) | {
        "events": len(es), "residues_before": med("residues_before"),
        "residues_after": med("residues_after")})
  return out


def by_gene(positions, events):
  p = tally(positions, ["group", "gene", "error"])
  e = tally(events, ["group", "gene", "error"])
  out = []
  for k in sorted(set(p) | set(e)):
    out.append(dict(zip(["group", "gene", "error"], k)) | {
        "positions": p.get(k, (0, 0, 0))[0], "events": e.get(k, (0, 0, 0))[0],
        "segments": len({(r["sample_id"], r["segment"]) for r in positions +
                         events if (r["group"], r["gene"], r["error"]) == k}),
        "samples": len({r["sample_id"] for r in positions + events
                        if (r["group"], r["gene"], r["error"]) == k})})
  return out


def by_subtype(samples, positions):
  kinds = defaultdict(set)
  for r in positions:
    kinds[(r["group"], r["subtype"], r["error"])].add(r["sample_id"])
  total = Counter((s["group"], s["subtype"]) for s in samples)
  out = []
  for (group, subtype), n in sorted(total.items()):
    row = {"group": group, "subtype": subtype, "samples": n}
    for kind in ("region lost", "flank bases", "short parts and clipping",
                 "flucut junction trimming", "not at a junction"):
      row[kind] = len(kinds[(group, subtype, kind)])
    out.append(row)
  return out


def main():
  ap = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
  ap.add_argument("--dir", required=True)
  args = ap.parse_args()
  path = lambda name: os.path.join(args.dir, name)
  positions, events = tsv(path("error_positions.tsv")), tsv(
      path("error_events.tsv"))
  samples = tsv(path("error_samples.tsv"))
  write(path("errors_by_kind.tsv"), by_kind(positions),
        ["group", "error", "class_name", "positions", "segments", "samples"])
  write(path("errors_by_residue.tsv"), by_residue(positions),
        ["group", "error", "effect", "positions", "segments", "samples",
         "codons"])
  rows = by_effect(events)
  write(path("errors_by_effect.tsv"), rows,
        ["group", "error", "which consensus has the bases", "length",
         "frame", "stop", "reading frame of the cut consensus", "events",
         "residues_before", "residues_after"])
  write(path("errors_by_gene.tsv"), by_gene(positions, events),
        ["group", "gene", "error", "positions", "events", "segments",
         "samples"])
  write(path("errors_by_subtype.tsv"), by_subtype(samples, positions),
        ["group", "subtype", "samples", "region lost", "flank bases",
         "short parts and clipping", "flucut junction trimming",
         "not at a junction"])


if __name__ == "__main__":
  main()
