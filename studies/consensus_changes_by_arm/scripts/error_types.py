#!/usr/bin/env python3
# (c) 2026 Giorgio Gonnella
"""Sort the differences between the IRMA consensus of the raw reads and that
of the reads with the deletion reads cut into the two kinds of error that
deletion reads cause in the consensus of the raw reads, and say what the
insertions and deletions do to the protein.

  error_types.py --samples <irma_runs.tsv> --groups <samples_groups.tsv>
      --arm <arm> --support <support_changes.tsv> --info <samples.tsv>
      --labels <label=value> ... --out <dir> [--extra-junctions <file>]

<irma_runs.tsv> (work/irma_runs.tsv): sample, IRMA run of the raw reads,
IRMA run of the default run, classifier folder of the raw reads,
references; <samples_groups.tsv>: sample, consensus_dir, group (as for
count_events.py); <samples.tsv>: the dataset's table, for the subtype of
each sample.

The kinds, by where the difference lies in the consensus of the raw reads:

  region lost         the segment's raw consensus lacks a deleted region (a
                      run of at least LONG_INDEL columns that the cut
                      consensus has): the deletion genome was assembled
  flank bases         in a segment without such a region, within NEAR
                      columns of a junction of the classifier (at least
                      MIN_READS reads): reads aligned across the junction
  short parts and clipping
                      in a segment without such a region, away from a
                      junction, in a stretch covered by at least MIN_READS
                      parts of cut reads that are shorter than the minimum
                      read length of IRMA (the classifier's short_parts),
                      or a position that the cut reads turn into N, which
                      falls below the consensus support of IRMA once the
                      reads of short parts and those whose base is
                      soft-clipped in the alignment of the cut reads
                      (part_depth.py) are taken out: the assembler does
                      not count their bases as depth
  flucut junction trimming
                      a position that the cut reads turn into N, away from
                      a junction, that falls below the consensus support of
                      IRMA only once the reads whose base flucut removed
                      (the short end piece of a read cut at two junctions)
                      are taken out as well (part_depth.py)
  (flank bases also)  a position that the cut reads turn into N that falls
                      below the consensus support of IRMA only once the
                      reads that the aligner places at another column in
                      the cut run (the bases next to a junction that the
                      raw alignment had put on the other side) are taken
                      out too (part_depth.py): junctions of fewer than
                      MIN_READS reads
  not at a junction   none of these

Writes to <dir>:

  error_positions.tsv   the changed positions (those of count_events.py),
                        with their kind
  error_samples.tsv     the samples, with their subtype and group
  error_events.tsv      the insertions and deletions, of every length, with
                        their kind, the frame and the stop codon they give
                        (protein_effect.py), each applied alone to the cut
                        consensus
"""

import argparse
import csv
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
STUDIES = os.path.join(HERE, "..", "..")
sys.path[:0] = [os.path.join(STUDIES, "..", "eval-tools", "sample-runner"),
                os.path.join(STUDIES, "consensus_by_deletion_handling",
                             "scripts")]

import count_events as ce  # noqa: E402
import deletion_events as de  # noqa: E402
import junctions_of_classifier as junctions  # noqa: E402
from irma_before_after.irma_output import IrmaRun  # noqa: E402
from protein_effect import complete_frame, effect  # noqa: E402
from sample_runner import consensus_pairs as cp  # noqa: E402

NEAR = ce.NEAR
LOST, FLANK, SHORT, TRIMMED, NEITHER = (
    "region lost", "flank bases", "short parts and clipping",
    "flucut junction trimming", "not at a junction")
EVENT_COLUMNS = ["sample_id", "segment", "gene", "subtype", "group", "kind",
                 "error", "side", "length", "start", "homopolymer", "frame",
                 "stop", "residues_before", "residues_after", "cut_frame"]
POSITION_COLUMNS = ["sample_id", "segment", "gene", "subtype", "group",
                    "position", "kind", "before", "after", "class_name",
                    "effect", "residue", "error", "junction_distance"]


def read_table(path):
  with open(path, newline="") as handle:
    return list(csv.reader(handle, delimiter="\t"))


def error_kind(lost, distance, short=False, trimmed=False, moved=False):
  """The kind of a difference in a segment whose raw consensus has (lost) a
  deleted region or not, at <distance> columns from a junction, caused by
  short parts or clipping (short), by the trimming of flucut (trimmed), by
  reads that the aligner places on the other side of a junction (moved) or
  neither."""
  if lost:
    return LOST
  if distance is not None and distance <= NEAR:
    return FLANK
  if short:
    return SHORT
  if trimmed:
    return TRIMMED
  return FLANK if moved else NEITHER


def depth_causes(row):
  """(short, trimmed, moved) for a row of part_depth.tsv: whether the reads
  in short parts and those clipped in the cut alignment leave the position
  below the consensus support of IRMA, whether those and the reads whose
  base flucut removed do, and whether those and the reads that the aligner
  places at another column do."""
  raw, short, clipped, removed, elsewhere = (int(row[k]) for k in (
      "raw", "short_part", "clipped", "removed", "elsewhere"))
  floor = int(row["floor"]) if row["floor"] != "" else None
  if floor is None:
    return False, False, False
  return (short + clipped > 0 and raw - short - clipped < floor,
          removed > 0 and raw - short - clipped - removed < floor,
          elsewhere > 0 and raw - short - clipped - removed - elsewhere
          < floor)


def read_part_depth(path):
  """{(sample, segment, position): row} of part_depth.tsv."""
  if not path:
    return {}
  with open(path, newline="") as handle:
    return {(r["sample_id"], r["segment"], r["position"]): r
            for r in csv.DictReader(handle, delimiter="\t")}


def overlaps(stretches, first, last):
  """Whether the span [first, last] touches one of the stretches."""
  return any(a is not None and b is not None and a <= last and first <= b
             for a, b, _ in stretches)


def distance_to(juncs, first, last):
  """The columns from the span [first, last] to the closest junction side."""
  best = None
  for a, b, _ in juncs:
    for side in (a, b):
      if side is None:
        continue
      d = 0 if first <= side <= last else min(abs(first - side),
                                              abs(last - side))
      best = d if best is None else min(best, d)
  return best


def cut_sequence(plain, amended):
  """The amended consensus as a string of its bases, one per plain base."""
  at = cp.amended_at(plain, amended)
  return "".join(at.get(i, "N") for i in range(1, len(plain) + 1))


def event_effect(e, seq_raw, seq_arm):
  """(frame, stop, residues before, residues after) of an event, applied
  to the cut consensus."""
  cols = e["cols"]
  if e["side"] == "arm":  # the raw consensus lacks bases the cut one has
    first = min(c["pos_b"] for c in cols)
    return effect(seq_arm, first - 1, len(cols))
  inserted = "".join(seq_raw[c["pos_a"] - 1] for c in cols)
  return effect(seq_arm, cols[0]["near_b"], 0, inserted)


def segment_events(base, pa, am_a, pb, am_b, diffs, juncs, shorts, info):
  """The rows of the events of one segment."""
  events = [e for e in de.event_rows(diffs, pa, pb) if e["kind"] != "end"]
  lost = any(e["kind"] == "deleted region" and e["side"] == "arm"
             for e in events)
  seq_raw, seq_arm = cut_sequence(pa, am_a), cut_sequence(pb, am_b)
  rows = []
  for e in events:
    first = int(e["start"] or 0)
    last = first + (int(e["length"]) - 1 if e["side"] == "raw" else 0)
    frame, stop, before, after = event_effect(e, seq_raw, seq_arm)
    rows.append(base | info | {
        "kind": e["kind"], "side": e["side"], "length": e["length"],
        "start": e["start"], "homopolymer": e["homopolymer"],
        "error": error_kind(lost, distance_to(juncs, first, last),
                            overlaps(shorts, first, last)),
        "frame": frame, "stop": stop, "residues_before": before,
        "residues_after": after,
        "cut_frame": complete_frame(base["gene"], before)})
  return rows, lost


def read_extra(path):
  """{sample: {segment: [(from, to, reads)]}} of a junction table
  (split_read_junctions.py)."""
  out = {}
  if path:
    with open(path, newline="") as handle:
      for r in csv.DictReader(handle, delimiter="\t"):
        out.setdefault(r["sample_id"], {}).setdefault(
            int(r["segment"]), []).append(
                (int(r["from"]), int(r["to"]), int(r["reads"])))
  return out


def sample_events(run, info, classifier, arm, extra=None):
  """(event rows, {segment: lost}, junctions, short-part stretches) of one
  sample; <extra> are junctions from another source, {segment: [(from, to,
  reads)]}."""
  raw, other = run[1], run[2].replace("flucut-default", "flucut-" + arm)
  juncs = junctions.load(classifier, IrmaRun(raw)) if classifier else {}
  shorts = junctions.load_short_parts(classifier, IrmaRun(raw)) \
      if classifier else {}
  for seg, js in (extra or {}).items():
    juncs.setdefault(seg, []).extend(js)
  rows, lost = [], {}
  for n, gene, virus, (pa, am_a), (pb, am_b), agree in de.segments(raw,
                                                                   other):
    diffs = de.supported(cp.compare_segment(pa, am_a, pb, am_b), *agree)
    base = {"sample_id": run[0], "segment": n, "gene": gene}
    got, lost[str(n)] = segment_events(base, pa, am_a, pb, am_b, diffs,
                                       juncs.get(n, []), shorts.get(n, []),
                                       info)
    rows += got
  return rows, lost, juncs, shorts


def position_rows(rows, lost, juncs, shorts, depth, info):
  """The changed positions of one sample with their kind."""
  out = []
  for r in rows:
    p = ce.position(r)
    short, trimmed, moved = depth_causes(depth[(r["sample_id"], r["segment"],
                                         str(p))]) \
        if (r["sample_id"], r["segment"], str(p)) in depth \
        else (False, False, False)
    near = junctions.distance(juncs.get(int(r["segment"]), []), p) if p \
        else (None, 0)
    out.append({"sample_id": r["sample_id"], "segment": r["segment"],
                "gene": r["gene"], "class_name": ce.class_name(r),
                "position": p if p is not None else "",
                "kind": r["kind"], "before": r["before"], "after": r["after"],
                "effect": r.get("effect", ""),
                "residue": r.get("residue", ""),
                "junction_distance": near[0] if near[0] is not None else "",
                "error": error_kind(
                    lost.get(r["segment"], False), near[0],
                    bool(p) and bool(junctions.inside(
                        shorts.get(int(r["segment"]), []), p)) or short,
                    trimmed, moved)}
               | info)
  return out


def main():
  ap = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
  ap.add_argument("--samples", required=True)
  ap.add_argument("--groups", required=True)
  ap.add_argument("--arm", required=True)
  ap.add_argument("--support", required=True)
  ap.add_argument("--info", required=True)
  ap.add_argument("--labels", nargs="+", required=True)
  ap.add_argument("--out", required=True)
  ap.add_argument("--part-depth", default="",
                  help="part_depth.tsv, for the positions that the cut "
                  "reads turn into N")
  ap.add_argument("--extra-junctions", default="",
                  help="junction table of split_read_junctions.py, for "
                  "samples without a classifier folder")
  args = ap.parse_args()
  extra = read_extra(args.extra_junctions)
  depth = read_part_depth(args.part_depth)
  grouped = [tuple(r) for r in read_table(args.groups)]
  labels = ce.group_of(grouped, args.labels)
  table = {r["sample"]: r for r in csv.DictReader(open(args.info),
                                                  delimiter="\t")}
  changed = ce.changed_positions(grouped, args.arm, args.support)
  by_sample = {}
  for r in changed:
    by_sample.setdefault(r["sample_id"], []).append(r)
  events, positions = [], []
  for run in read_table(args.samples):
    sample = run[0]
    if sample not in labels:
      continue
    info = {"subtype": table[sample]["subtype"], "group": labels[sample]}
    classifier = run[3] if len(run) > 3 else ""
    got, lost, juncs, shorts = sample_events(run, info, classifier, args.arm,
                                             extra.get(sample))
    events += got
    positions += position_rows(by_sample.get(sample, []), lost, juncs, shorts,
                           depth, info)
  os.makedirs(args.out, exist_ok=True)
  write = lambda name, rows, cols: ce.write(os.path.join(args.out, name),
                                            rows, cols)
  write("error_events.tsv", events, EVENT_COLUMNS)
  write("error_positions.tsv", positions, POSITION_COLUMNS)
  write("error_samples.tsv", [
      {"sample_id": s, "subtype": table[s]["subtype"], "group": g}
      for s, g in labels.items()], ["sample_id", "subtype", "group"])
  print(f"{len(events)} events, {len(positions)} positions",
        file=sys.stderr)


if __name__ == "__main__":
  main()
