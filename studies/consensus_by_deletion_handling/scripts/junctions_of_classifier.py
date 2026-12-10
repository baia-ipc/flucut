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
BIN = 10  # the classifier rounds positions down to a multiple of this


def load(classifier_dir, run, min_reads=MIN_READS):
  """Segment -> list of (from, to, reads), positions on the plain
  consensus of run (an IrmaRun); a side outside the consensus is None."""
  return _placed(classifier_dir, run, min_reads, lambda d: d["deletions"])


def load_short_parts(classifier_dir, run, min_reads=MIN_READS):
  """Segment -> list of (from, to, reads): the stretches covered by at
  least min_reads parts of reads cut at their deletions that are shorter
  than the minimum read length of the assembler (the classifier's
  `short_parts`), on the plain consensus of run; the end of a stretch is
  that of its last bin of BIN bases. Empty for a classifier run without a
  minimum read length."""
  out = _placed(classifier_dir, run, min_reads,
                lambda d: (d.get("short_parts") or {}).get("clusters", []))
  return {n: [(a, None if b is None else b + BIN - 1, r)
              for a, b, r in stretches] for n, stretches in out.items()}


def _placed(classifier_dir, run, min_reads, clusters_of):
  """The clusters of the summary that clusters_of picks, placed on the
  consensus."""
  with open(os.path.join(classifier_dir, "classifier_summary.json")) as f:
    d = json.load(f)
  references_fasta = os.path.join(classifier_dir, "references.fasta")
  segment_of = {r["name"]: r["segment"] for r in d["references"]}
  seqs = fasta_by_name(references_fasta)
  maps = {}
  out = {}
  for c in clusters_of(d):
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


def inside(stretches, pos):
  """The reads of the stretch that contains pos (0 if none)."""
  for a, b, reads in stretches:
    if a is not None and b is not None and a <= pos <= b:
      return reads
  return 0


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
