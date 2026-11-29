"""Measures of one deletion junction.

A junction is the deleted interval [s, e] of a reference (1-based,
inclusive, as the post-hoc tool writes it). Its breakpoints are the last
base kept before the deletion, L = s - 1, and the first base kept after
it, R = e + 1.
"""
from collections import Counter

import numpy as np


def breakpoints(s: int, e: int) -> tuple[int, int]:
  """(L, R) of the deleted interval [s, e]."""
  return s - 1, e + 1


def microhomology(seq: str, s: int, e: int) -> int:
  """Length of the stretch shared by the two breakpoints of the deleted
  interval [s, e] of `seq` (1-based, inclusive).

  The read is seq[..L] + seq[R..]. The same read results if the deletion
  is moved k bases to the right when the first k deleted bases equal the
  k bases after the deletion, and k bases to the left when the k bases
  before it equal its last k bases. The microhomology is the sum of the
  two largest such shifts: every placement of the junction within the
  shared stretch gives the same value, so it does not depend on where
  the aligner put the gap. Only A, C, G and T match. The value is at
  most the length of the deletion.
  """
  n = len(seq)
  s0, e0 = s - 1, e - 1          # 0-based, inclusive
  length = e0 - s0 + 1
  right = 0
  while (right < length and e0 + 1 + right < n
         and seq[s0 + right] == seq[e0 + 1 + right]
         and seq[s0 + right] in "ACGT"):
    right += 1
  left = 0
  while (left + right < length and s0 - 1 - left >= 0
         and seq[s0 - 1 - left] == seq[e0 - left]
         and seq[e0 - left] in "ACGT"):
    left += 1
  return left + right


def cluster_junctions(counts: Counter, tolerance: int
                      ) -> tuple[list[tuple[int, int, int, int]],
                                 dict[tuple[int, int], int]]:
  """Group the deleted intervals of one reference into junctions.

  `counts` maps (s, e) to the reads with that interval. The most frequent
  interval not yet assigned starts a junction and takes every unassigned
  interval whose two ends are both within `tolerance` bases of its own;
  ties are broken by position, so the result does not depend on the
  order of the input. Returns the junctions, as (s, e, reads, intervals)
  with (s, e) the interval that started it, in that order, and the index
  of the junction of each interval.
  """
  order = sorted(counts, key=lambda k: (-counts[k], k[0], k[1]))
  t = max(tolerance, 1)
  grid: dict[tuple[int, int], list[tuple[int, int]]] = {}
  for k in order:
    grid.setdefault((k[0] // t, k[1] // t), []).append(k)
  assigned: dict[tuple[int, int], int] = {}
  junctions = []
  for k in order:
    if k in assigned:
      continue
    idx = len(junctions)
    reads = intervals = 0
    gs, ge = k[0] // t, k[1] // t
    for ds in (-1, 0, 1):
      for de in (-1, 0, 1):
        for other in grid.get((gs + ds, ge + de), ()):
          if other in assigned:
            continue
          if abs(other[0] - k[0]) <= tolerance and \
                  abs(other[1] - k[1]) <= tolerance:
            assigned[other] = idx
            reads += counts[other]
            intervals += 1
    junctions.append((k[0], k[1], reads, intervals))
  return junctions, assigned


def nearest_distance(position: int, sites: np.ndarray) -> int:
  """Distance in bases from `position` to the nearest of the sorted
  `sites`; -1 if there are none."""
  if sites.size == 0:
    return -1
  i = int(np.searchsorted(sites, position))
  best = None
  for j in (i - 1, i):
    if 0 <= j < sites.size:
      d = abs(int(sites[j]) - position)
      best = d if best is None or d < best else best
  return best


def terminal_distances(L: int, R: int, length: int, t12: int, t13: int
                       ) -> tuple[int, int]:
  """Bases between each breakpoint and the terminal primer on its side:
  from the end of the Uni12 terminus (record position t12; 0 if the
  record begins after it) to L, and from R to the start of the Uni13
  terminus (record position length - t13 + 1)."""
  return L - t12, (length - t13 + 1) - R
