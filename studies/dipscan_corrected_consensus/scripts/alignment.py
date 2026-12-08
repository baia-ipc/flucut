"""One sequence projected on another, column by column.

Global alignment with free end gaps (irma_before_after.align): a shorter
sequence is not forced to the ends of the longer one, N and IUPAC codes
match their bases.
"""

from irma_before_after.align import IUPAC, columns  # noqa: F401


def project(base, other, lo=1, hi=None):
  """`other` on `base`. Returns at, insertions:
  at          position of base (1-based) -> character of other there
              ("-" where other has a gap); positions before the first and
              after the last aligned base of other are missing
  insertions  position of base -> number of bases of other inserted after
              it, counted for positions lo <= p < hi (default: all)."""
  hi = len(base) + 1 if hi is None else hi
  cols = columns(base, other)
  aligned = [i for i, j, _, _ in cols if i is not None and j is not None]
  if not aligned:
    return {}, {}
  first, last = aligned[0], aligned[-1]
  at, insertions, prev = {}, {}, None
  for i, j, _, y in cols:
    if i is not None:
      prev = i
      if first <= i <= last:
        at[i] = y if j is not None else "-"
    elif prev is not None and lo <= prev < hi and prev < last:
      insertions[prev] = insertions.get(prev, 0) + 1
  return at, insertions


def runs(positions):
  """Runs of consecutive numbers in a sorted list, as (first, last)."""
  out = []
  for p in positions:
    if out and out[-1][1] == p - 1:
      out[-1][1] = p
    else:
      out.append([p, p])
  return [tuple(r) for r in out]


def trim_to(base, other):
  """`other` without the bases before and after the part that aligns with
  `base` (DIPScan extends a consensus at its ends with bases of its
  reference genome)."""
  if other == base:
    return other
  joined = [j for i, j, _, _ in columns(base, other)
            if i is not None and j is not None]
  return other[joined[0] - 1:joined[-1]] if joined else other
