"""Deletion junctions of a sample, on the plain consensus of an IRMA run.

The classifier maps every read to the closest reference of its panel and
groups the internal deletions it finds by their two ends (rounded to 10
bases): classifier_summary.json, list "deletions" ({reference, from, to,
reads}); the references are in references.fasta of the same folder.
Each reference is aligned to the consensus of its segment to place the
two ends (junction sides) on the consensus.
"""

import json
import os

from irma_before_after.align import columns
from studylib.sequences import fasta_by_name

MIN_READS = 20  # clusters with fewer reads are left out


def load(classifier_dir, run, min_reads=MIN_READS):
  """Segment -> list of (from, to, reads), positions on the plain
  consensus of run (an IrmaRun); a side outside the consensus is None."""
  with open(os.path.join(classifier_dir, "classifier_summary.json")) as f:
    d = json.load(f)
  references_fasta = os.path.join(classifier_dir, "references.fasta")
  segment_of = {r["name"]: r["segment"] for r in d["references"]}
  seqs = fasta_by_name(references_fasta)
  maps = {}
  out = {}
  for c in d["deletions"]:
    if c["reads"] < min_reads or c["reference"] not in segment_of:
      continue
    n = segment_of[c["reference"]]
    cons = run.plain(n)
    if cons is None:
      continue
    if c["reference"] not in maps:
      m = {}
      for i, j, _, _ in columns(seqs[c["reference"]], cons):
        if i is not None and j is not None:
          m[i] = j
      maps[c["reference"]] = m
    m = maps[c["reference"]]
    out.setdefault(n, []).append((_near(m, c["from"]), _near(m, c["to"]),
                                  c["reads"]))
  return out


def _near(m, pos, span=10):
  """The consensus position of reference position pos, or of the
  closest one within span that has one."""
  for d in range(span + 1):
    for p in (pos - d, pos + d):
      if p in m:
        return m[p]
  return None


def distance(junctions, pos):
  """Distance from pos to the closest side of a junction, and the
  reads of that cluster (None, 0 without junctions)."""
  best = (None, 0)
  for a, b, reads in junctions:
    for side in (a, b):
      if side is None:
        continue
      d = abs(pos - side)
      if best[0] is None or d < best[0]:
        best = (d, reads)
  return best
