# (c) 2026 Giorgio Gonnella
"""Measures of deletion junctions: microhomology, and recurrence between
samples.

A junction is the deleted interval [s, e] of a reference (1-based,
inclusive). Its breakpoints are the last base kept before the deletion,
L = s - 1, and the first base kept after it, R = e + 1. Junctions are
compared on one coordinate frame per segment: two junctions of different
samples are the same if both breakpoints are within the tolerance.
"""
import numpy as np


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


def matched_samples(L: np.ndarray, R: np.ndarray, S: np.ndarray,
                    tolerance: int) -> list[np.ndarray]:
  """For each junction i (breakpoints L[i], R[i] of sample S[i], all on
  one frame), the sorted samples other than S[i] that have a junction
  with both breakpoints within `tolerance` bases."""
  t = max(tolerance, 1)
  gl, gr = L // t, R // t
  cells: dict[tuple[int, int], np.ndarray] = {}
  order = np.lexsort((gr, gl))
  keys = np.stack([gl[order], gr[order]], axis=1)
  if len(order):
    bounds = np.flatnonzero(np.any(np.diff(keys, axis=0) != 0, axis=1)) + 1
    for chunk in np.split(order, bounds):
      cells[(int(gl[chunk[0]]), int(gr[chunk[0]]))] = chunk
  out: list[np.ndarray] = [np.empty(0, dtype=np.int64)] * len(L)
  for (cl, cr), members in cells.items():
    cand = [cells[(cl + a, cr + b)] for a in (-1, 0, 1) for b in (-1, 0, 1)
            if (cl + a, cr + b) in cells]
    cand = np.concatenate(cand)
    ok = (np.abs(L[members][:, None] - L[cand][None, :]) <= tolerance) & \
         (np.abs(R[members][:, None] - R[cand][None, :]) <= tolerance) & \
         (S[members][:, None] != S[cand][None, :])
    for row, i in enumerate(members):
      out[i] = np.unique(S[cand[ok[row]]])
  return out


def random_junctions(L: np.ndarray, R: np.ndarray, n: int, min_deletion: int,
                     rng: np.random.Generator) -> tuple[np.ndarray, np.ndarray]:
  """`n` junctions whose left breakpoint is drawn from `L` and right
  breakpoint from `R`, independently, keeping pairs that delete at least
  `min_deletion` bases (drawn again otherwise, up to 100 times)."""
  outL = np.empty(n, dtype=np.int64)
  outR = np.empty(n, dtype=np.int64)
  todo = np.arange(n)
  for _ in range(100):
    if todo.size == 0:
      break
    a = rng.choice(L, size=todo.size)
    b = rng.choice(R, size=todo.size)
    ok = b - a - 1 >= min_deletion
    outL[todo[ok]], outR[todo[ok]] = a[ok], b[ok]
    todo = todo[~ok]
  keep = np.ones(n, dtype=bool)
  keep[todo] = False
  return outL[keep], outR[keep]
