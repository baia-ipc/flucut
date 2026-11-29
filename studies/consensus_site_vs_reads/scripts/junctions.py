"""The deletion junctions of a sample, placed on the consensus.

the mapping check maps every read to the closest reference of a panel and
groups the internal deletions it finds by their two ends (rounded to 10
bases): `posthoc_summary.json`, list `deletions` ({reference, from, to,
reads}). Each reference is aligned to the consensus of its segment, which
places the two sides of a junction on the consensus.
"""

import json

from irma_before_after.align import columns
from studylib.sequences import fasta_by_name


def load(posthoc_json, references_fasta, consensus_of, min_reads):
  """Segment -> list of (from, to, reads) on the consensus;
  `consensus_of(segment)` gives the consensus of a segment, and a side
  that falls outside it is None."""
  with open(posthoc_json) as f:
    d = json.load(f)
  segment_of = {r["name"]: r["segment"] for r in d["references"]}
  seqs = fasta_by_name(references_fasta)
  maps = {}
  out = {}
  for c in d["deletions"]:
    if c["reads"] < min_reads or c["reference"] not in segment_of:
      continue
    n = segment_of[c["reference"]]
    cons = consensus_of(n)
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
  """The consensus position of reference position `pos`, or of the
  closest position within `span` that has one."""
  for d in range(span + 1):
    for p in (pos - d, pos + d):
      if p in m:
        return m[p]
  return None
