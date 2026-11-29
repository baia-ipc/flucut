"""Sequences: a reference record given the bases of a sample, and
positions carried from one record to another."""
import edlib
import numpy as np

BASES = set("ACGT")


def _columns(cigar: str):
  """(operation, length) pairs of an extended CIGAR string."""
  num = ""
  for c in cigar:
    if c.isdigit():
      num += c
    else:
      yield c, int(num)
      num = ""


def align_infix(query: str, target: str) -> dict:
  """edlib alignment of `query` anywhere inside `target` (free end gaps
  in the target), with the path."""
  return edlib.align(query, target, mode="HW", task="path")


def adapted_sequence(record: str, consensus: str) -> tuple[str, float]:
  """The record with the bases of the sample: the consensus is aligned
  inside the record, and at every aligned column where the consensus has
  one of A, C, G, T that base replaces the record's. Insertions and
  deletions are not applied, so positions stay those of the record (as
  the post-hoc tool does with the reads). Returns the sequence and the
  identity of the alignment (matching columns over the columns where
  both have a base; a long deletion of the consensus, as in the
  consensus of a deleted genome, does not lower it)."""
  aln = align_infix(consensus, record)
  if aln["editDistance"] < 0 or not aln["locations"]:
    return record, 0.0
  t = aln["locations"][0][0]
  q = 0
  out = list(record)
  match = cols = 0
  for op, n in _columns(aln["cigar"]):
    if op in "=X":
      for _ in range(n):
        b = consensus[q]
        if b in BASES:
          out[t] = b
        match += op == "="
        cols += 1
        q += 1
        t += 1
    elif op == "I":          # base of the consensus only
      q += n
    elif op == "D":          # base of the record only
      t += n
  return "".join(out), match / cols if cols else 0.0


def position_map(source: str, target: str) -> tuple[np.ndarray, float]:
  """For each 1-based position of `source`, the 1-based position of
  `target` it aligns to (global alignment); a position in a gap of the
  target takes the last aligned position before it. Index 0 is unused.
  Returns the map and the identity of the alignment (matching columns
  over the columns where both have a base)."""
  aln = edlib.align(source, target, mode="NW", task="path")
  m = np.zeros(len(source) + 1, dtype=np.int64)
  s = t = 0
  match = cols = 0
  last = 0
  for op, n in _columns(aln["cigar"]):
    if op in "=X":
      for _ in range(n):
        s += 1
        t += 1
        m[s] = t
        last = t
      match += n if op == "=" else 0
      cols += n
    elif op == "I":          # in the source only
      for _ in range(n):
        s += 1
        m[s] = max(last, 1)
    elif op == "D":          # in the target only
      t += n
  return m, match / cols if cols else 0.0
