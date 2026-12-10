#!/usr/bin/env python3
# (c) 2026 Giorgio Gonnella
"""What an arm changes in the consensus, counted by group: the positions,
where they lie relative to the deleted regions (the runs of 10 or more bases
that one consensus sequence has and the other lacks), the insertions and
deletions, and the reading frames.

  count_events.py --samples <samples.tsv> --groups <label=value> ...
      --arm <arm> --support <support_changes.tsv> --events <events.tsv>
      --frames <frames.tsv> --out <dir>

<samples.tsv>: sample, consensus_dir, group (as run.sh writes it);
<events.tsv> and <frames.tsv> are written by deletion_events.py
(indel_events.tsv, polymerase_frames.tsv). The changed positions are the
rows of the arm's changes.tsv and its positions that become N
(support_changes.py). Writes to <dir>:

  deletions_totals.tsv          samples, samples with a change, positions
  deletions_by_location.tsv     positions by class and kind, and by where they
                                lie: next to a deleted region (NEAR columns
                                of it), elsewhere in a segment with one, in a
                                segment without one
  deletions_by_gene.tsv         positions, segments and samples by gene
  deletions_by_sample.tsv       positions by class, for every sample
  deletions_positions.tsv       the changed positions themselves: sample,
                                segment, position, kind, class, bases before
                                and after, residue and effect, where they lie
  deletions_regions.tsv   the segments with a deleted region, by the side
                                that lacks the bases
  deletions_event_counts.tsv    the insertions and deletions by kind, side,
                                length class, frame, homopolymer (a run of
                                HOMOPOLYMER bases or more) and whether the
                                segment has a deleted region
  deletions_frame_counts.tsv    the polymerase segments by the state of their
                                reading frame in the raw and the arm consensus
"""

import argparse
import csv
import os
import statistics
import sys
from collections import Counter, defaultdict

from arm_tables import arm_rows, group_of, read_samples, write
from table_by_site import read_rows

NEAR = 20            # columns: a position this close to a deleted region
                     # is next to it
POSITION_COLUMNS = ["group", "sample_id", "segment", "gene", "position",
                    "kind", "class_name", "location", "before", "after",
                    "residue", "aa_before", "aa_after", "effect"]
HOMOPOLYMER = 4      # bases: a run this long is a homopolymer
CLASSES = ["base", "ambiguity code", "N"]
LENGTH_CLASSES = [(1, "1-9"), (10, "10-19"), (20, "20-49"), (50, "50-199"),
                  (200, "200 or more")]


def length_class(n):
  return [label for low, label in LENGTH_CLASSES if n >= low][-1]


def position(row):
  """The position in the consensus of the raw reads (the one next to it for
  an insertion), or None."""
  p = row["pos_before"] or row["near_before"]
  return int(float(p)) if p else None


def region_spans(events, kinds=("deleted region",)):
  """{(sample, segment): [(first, last)]} of the deleted regions (the events of
  these kinds), on the consensus of the raw reads: the bases the raw
  consensus has, or the position after which the arm's bases come."""
  spans = defaultdict(list)
  for e in events:
    if e["kind"] in kinds:
      first = int(float(e["start"] or 0))
      last = first + int(e["length"]) - 1 if e["side"] == "raw" else first
      spans[(e["sample_id"], e["segment"])].append((first, last))
  return spans


def location(row, spans):
  """next to a deleted region, elsewhere in a segment with one, or in a
  segment without one."""
  mine = spans.get((row["sample_id"], str(row["segment"])))
  if not mine:
    return "segment without a deleted region"
  p = position(row)
  if p is not None and any(first - NEAR <= p <= last + NEAR
                           for first, last in mine):
    return "next to a deleted region"
  return "elsewhere in a segment with a deleted region"


def class_name(row):
  return {"low_depth": "N", "mixed_changed": "ambiguity code",
          "base_changed": "base"}[row["class"]]


def changed_positions(samples, arm, support):
  """The positions the arm changes, for the samples with its tables."""
  extra = defaultdict(list)
  for r in read_rows(support):
    if r["pair"] == arm:
      extra[r["sample_id"]].append(r)
  rows = []
  for sample, directory, _ in samples:
    got = arm_rows(directory, arm, "changes.tsv")
    if got is not None:
      rows += [r | {"sample_id": sample} for r in got + extra[sample]]
  return rows


def count(rows, keys, label):
  """Positions, segments and samples of <rows> for each value of <keys>."""
  n, seq, smp = Counter(), defaultdict(set), defaultdict(set)
  for r in rows:
    k = tuple(r[c] for c in keys)
    n[k] += 1
    seq[k].add((r["sample_id"], r["segment"]))
    smp[k].add(r["sample_id"])
  return [dict(zip(keys, k)) | {label: n[k], "segments": len(seq[k]),
                                "samples": len(smp[k])} for k in sorted(n)]


def sample_table(samples, rows, groups):
  """The positions of each sample (also those with none) by class."""
  c = Counter((r["sample_id"], r["class_name"]) for r in rows)
  return [{"group": groups[s], "sample_id": s,
           "positions": sum(c[(s, k)] for k in CLASSES)} |
          {k: c[(s, k)] for k in CLASSES} for s, _, _ in samples]


def region_table(events, groups):
  seen = {}
  for e in events:
    if e["kind"] == "deleted region":
      k = (e["sample_id"], e["segment"], e["gene"], e["side"])
      seen[k] = seen.get(k, 0) + int(e["length"])
  per = defaultdict(list)
  for (s, seg, gene, side), total in seen.items():
    per[(groups[s], gene, side)].append((s, total))
  out = []
  for (group, gene, side), items in sorted(per.items()):
    lengths = sorted(t for _, t in items)
    out.append({"group": group, "gene": gene, "side lacking the bases":
                "arm" if side == "raw" else "raw", "segments": len(items),
                "samples": len({s for s, _ in items}),
                "minimum": lengths[0], "median": statistics.median(lengths),
                "maximum": lengths[-1]})
  return out


def event_table(events, groups, spans):
  c = Counter()
  for e in events:
    short = e["kind"] == "short"
    hp = ("homopolymer" if int(e["homopolymer"]) >= HOMOPOLYMER else "other") \
        if short else "not applicable"
    key = (groups[e["sample_id"]], e["kind"], e["side"],
           length_class(int(e["length"])), e["frame"] or "not applicable", hp,
           "with a deleted region" if (e["sample_id"], e["segment"]) in spans
           else "without a deleted region")
    c[key] += 1
  return [dict(zip(["group", "kind", "side with the bases", "length",
                    "frame", "context", "segment"], k)) | {"events": n}
          for k, n in sorted(c.items())]


def frame_table(frames, groups):
  c = Counter((groups[f["sample_id"]], f["state_raw"], f["state_arm"])
              for f in frames)
  return [{"group": g, "raw": a, "arm": b, "segments": n}
          for (g, a, b), n in sorted(c.items())]


def totals(samples, rows, groups):
  out = []
  for group in sorted(set(groups.values())):
    mine = {s for s, _, _ in samples if groups[s] == group}
    got = [r for r in rows if r["sample_id"] in mine]
    out.append({"group": group, "samples": len(mine),
                "samples with a change": len({r["sample_id"] for r in got}),
                "positions": len(got),
                "segments": len({(r["sample_id"], r["segment"])
                                 for r in got})})
  return out


def tsv(path):
  with open(path, newline="") as handle:
    return list(csv.DictReader(handle, delimiter="\t"))


def main():
  ap = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
  ap.add_argument("--samples", required=True)
  ap.add_argument("--groups", nargs="+", required=True)
  ap.add_argument("--arm", required=True)
  ap.add_argument("--support", required=True)
  ap.add_argument("--events", required=True)
  ap.add_argument("--frames", required=True)
  ap.add_argument("--out", required=True)
  args = ap.parse_args()
  samples = read_samples(args.samples)
  groups = group_of(samples, args.groups)
  events, frames = tsv(args.events), tsv(args.frames)
  events = [e for e in events if e["sample_id"] in groups]
  frames = [f for f in frames if f["sample_id"] in groups]
  rows = [r for r in changed_positions(samples, args.arm, args.support)
          if r["sample_id"] in groups]
  spans = region_spans(events)
  for r in rows:
    r["group"], r["class_name"] = groups[r["sample_id"]], class_name(r)
    r["location"] = location(r, spans)
    r["indel"] = "indel" if r["kind"] == "indel" else "other"
  os.makedirs(args.out, exist_ok=True)
  out = lambda name: os.path.join(args.out, name)
  write(out("deletions_totals.tsv"), totals(samples, rows, groups),
        ["group", "samples", "samples with a change", "positions",
         "segments"])
  write(out("deletions_by_location.tsv"),
        count(rows, ["group", "location", "class_name", "indel"],
              "positions"),
        ["group", "location", "class_name", "indel", "positions",
         "segments", "samples"])
  write(out("deletions_by_gene.tsv"),
        count(rows, ["group", "gene", "class_name"], "positions"),
        ["group", "gene", "class_name", "positions", "segments", "samples"])
  write(out("deletions_positions.tsv"),
        [r | {"position": position(r)} for r in rows], POSITION_COLUMNS)
  write(out("deletions_by_sample.tsv"), sample_table(samples, rows, groups),
        ["group", "sample_id", "positions"] + CLASSES)
  st = region_table(events, groups)
  write(out("deletions_regions.tsv"), st,
        list(st[0]) if st else ["group"])
  write(out("deletions_event_counts.tsv"), event_table(events, groups, spans),
        ["group", "kind", "side with the bases", "length", "frame",
         "context", "segment", "events"])
  write(out("deletions_frame_counts.tsv"), frame_table(frames, groups),
        ["group", "raw", "arm", "segments"])
  print(f"{len(rows)} positions, {len(events)} events", file=sys.stderr)


if __name__ == "__main__":
  main()
