#!/usr/bin/env python3
# (c) 2026 Giorgio Gonnella
"""The insertions and deletions between the IRMA consensus of the raw reads
and that of an arm, of every length, and the reading frame of the three
polymerase proteins in each.

  deletion_events.py --samples <samples.tsv> --arm <arm> --events <file>
      --frames <file>

<samples.tsv> has the columns sample, irma_untrimmed_dir (IRMA run of the
raw reads) and irma_dir (IRMA run of the default flucut run; the arm's run
is the directory with `flucut-default` renamed `flucut-<arm>`), without a
header. The two consensus sequences of a segment are aligned as in the tables
of changes (consensus_pairs.compare_segment) and only the columns the tables
list are kept (at least MIN_SUPPORT reads agree on the side with a base); a
run of consecutive columns with a gap on the same side is one event.

--events: a row for each event, with its kind (`short`: fewer than
LONG_INDEL = 10 columns, or the limit the dataset file names for the arm;
`deleted region`: at least that many; `end`: at the end of the segment,
where one consensus reaches further), the side that has the
bases (`raw` or `arm`), its length and its first position in the consensus
of the raw reads (the position before it for an insertion). For the short
events: the longest run of one base it touches (homopolymer) and whether
its length is a multiple of three (`in frame`); a deleted region has neither
(the frame of a segment is judged by the longest open reading frame, below).

--frames: for each polymerase segment of influenza A, the length and the
longest open reading frame of each consensus and the state of each:
`intact` (the open reading frame has at least 98% of the residues of the
protein), `short` (not intact, and the consensus is shorter than 98% of the
coding sequence) or `frame broken` (not intact, the consensus is long
enough: a frameshift or a stop codon).
"""

import argparse
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path[:0] = [os.path.join(HERE, "..", "..", "..", "eval-tools",
                             "sample-runner")]

from sample_runner import consensus_pairs as cp  # noqa: E402
from sample_runner.consensus_rows import homopolymer  # noqa: E402
from sample_runner.settings import long_indel_limits  # noqa: E402

from arm_tables import read_samples, write  # noqa: E402

# influenza A: the residues of the protein and the nucleotides of the coding
# sequence of each polymerase segment
POLYMERASES = {"PB2": (759, 2280), "PB1": (757, 2274), "PA": (716, 2151)}
INTACT = 0.98
STOPS = {"TAA", "TAG", "TGA"}
EVENT_COLUMNS = ["sample_id", "segment", "gene", "kind", "side", "length",
                 "start", "homopolymer", "frame"]
FRAME_COLUMNS = ["sample_id", "segment", "gene", "length_raw", "length_arm",
                 "orf_raw", "orf_arm", "state_raw", "state_arm"]


def longest_orf(sequence):
  """The residues of the longest open reading frame (from an ATG to the
  next stop codon or the end) of a consensus; a codon with an N or an
  ambiguity code is not a stop."""
  seq = sequence.replace("-", "")
  best = 0
  for frame in range(3):
    start = None
    for i in range(frame, len(seq) - 2, 3):
      codon = seq[i:i + 3]
      if start is None and codon == "ATG":
        start = i
      if start is not None and codon in STOPS:
        best, start = max(best, (i - start) // 3), None
    if start is not None:
      best = max(best, (len(seq) - start) // 3)
  return best


def state(length, orf, gene):
  protein, coding = POLYMERASES[gene]
  if orf >= INTACT * protein:
    return "intact"
  return "short" if length < INTACT * coding else "frame broken"


def event_rows(diffs, plain_a, plain_b):
  """The events of the differing columns of one segment."""
  events, run = [], []

  def close():
    if not run:
      return
    side = "raw" if run[0]["pos_b"] is None else "arm"
    kind = {"indel": "short", "long_indel": "deleted region",
            "length": "end"}[run[0]["kind"]]
    plain, pos = (plain_a, "pos_a") if side == "raw" else (plain_b, "pos_b")
    spots = [d[pos] for d in run if d[pos]]
    short = kind == "short"
    events.append({
        "kind": kind, "side": side, "length": len(run),
        "start": run[0]["pos_a"] or run[0]["near_a"],
        "homopolymer": max([homopolymer(plain, p) for p in spots] or [0])
        if short else "",
        "frame": ("in frame" if len(run) % 3 == 0 else "shifts frame")
        if short else "",
        "cols": list(run)})
    run.clear()

  for d in diffs:
    if d["kind"] not in ("indel", "long_indel", "length") or \
        (d["pos_a"] is not None and d["pos_b"] is not None):
      close()
      continue
    if run and (d["kind"] != run[-1]["kind"] or
                (d["pos_b"] is None) != (run[-1]["pos_b"] is None) or
                d["column"] != run[-1]["column"] + 1):
      close()
    run.append(d)
  close()
  return events


def supported(diffs, agree_a, agree_b):
  """The differing columns that count as changes: the same rule as the tables
  of changes (consensus_pairs.classify), which leaves out the columns with
  fewer than MIN_SUPPORT reads agreeing on one side."""
  keep = []
  for d in diffs:
    a = agree_a.get(d["pos_a"], {}).get("agree") if d["pos_a"] else None
    b = agree_b.get(d["pos_b"], {}).get("agree") if d["pos_b"] else None
    if cp.classify(d, a, b) in ("base_changed", "long_gap", "segment_end"):
      keep.append(d)
  return keep


def segments(raw_dir, arm_dir_):
  """(segment number, gene, virus, plain and amended consensus of each run,
  reads agreeing at each position of each run) of the segments both runs
  assembled."""
  a, b = cp.IrmaRun(raw_dir), cp.IrmaRun(arm_dir_)
  if not a.exists() or not b.exists():
    return
  for n in cp.GENES:
    pa, pb = a.plain(n), b.plain(n)
    am_a, am_b = a.amended(n), b.amended(n)
    if pa and pb and am_a and am_b:
      yield (n, a.genes[n], a.virus, (pa, am_a), (pb, am_b),
             (a.alleles(n), b.alleles(n)))


def main():
  ap = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
  ap.add_argument("--samples", required=True)
  ap.add_argument("--arm", required=True)
  ap.add_argument("--events", required=True)
  ap.add_argument("--frames", required=True)
  ap.add_argument("--dataset", help="the dataset file: its long_indel "
                  "limit of the arm (default: LONG_INDEL)")
  args = ap.parse_args()
  limit = (long_indel_limits(args.dataset) if args.dataset else {}).get(
      args.arm, cp.LONG_INDEL)
  events, frames = [], []
  for sample, raw, irma in read_samples(args.samples):
    other = irma.replace("flucut-default", "flucut-" + args.arm)
    for n, gene, virus, (pa, am_a), (pb, am_b), agree in segments(raw, other):
      diffs = supported(cp.compare_segment(pa, am_a, pb, am_b, limit),
                        *agree)
      base = {"sample_id": sample, "segment": n, "gene": gene}
      events += [base | e for e in event_rows(diffs, pa, pb)]
      if virus == "A" and gene in POLYMERASES:
        orfs = longest_orf(am_a), longest_orf(am_b)
        lengths = len(am_a.replace("-", "")), len(am_b.replace("-", ""))
        frames.append(base | {
            "length_raw": lengths[0], "length_arm": lengths[1],
            "orf_raw": orfs[0], "orf_arm": orfs[1],
            "state_raw": state(lengths[0], orfs[0], gene),
            "state_arm": state(lengths[1], orfs[1], gene)})
  write(args.events, events, EVENT_COLUMNS)
  write(args.frames, frames, FRAME_COLUMNS)
  print(f"{len(events)} events, {len(frames)} polymerase segments",
        file=sys.stderr)


if __name__ == "__main__":
  main()
