"""The junction signature of a consensus column: is the base that A calls
there, and C does not, the base found at the same distance on the other
side of a deletion junction?

A read with an internal deletion is the segment from its start to the
last base before the deletion (L), then from the first base after it (R)
to its end. If the aligner carries the left flank k bases past L instead
of opening the gap, those k positions get the bases R, R+1, ... of the
read: the column L + k gets the base of the column L + k + n, n being
the length of the deletion. If it carries the right flank k bases before
R, the column R - k gets the base of the column R - k - n. In both cases
the column lies inside the deleted stretch, near one of its ends, and
the base it gets from the misaligned reads is that of the consensus n
columns away, on the far side of the junction. The columns outside the
deleted stretch are covered by the read's own flank and are not touched.

Junctions are given as deleted stretches (first and last deleted
column, 1-based, inclusive) on the consensus, with their reads.
"""

IUPAC = {"A": "A", "C": "C", "G": "G", "T": "T",
         "R": "AG", "Y": "CT", "S": "CG", "W": "AT", "K": "GT", "M": "AC",
         "B": "CGT", "D": "AGT", "H": "ACT", "V": "ACG", "N": ""}
WINDOW = 60      # columns inside a deleted stretch, from each of its ends
SHIFTS = [d for d in range(-5, 6) if d]  # offsets of the shifted null


def alleles(code):
  """The bases an amended consensus character stands for ('' for N, a
  gap or nothing)."""
  return IUPAC.get(str(code), "")


def added(a, c):
  """The bases A calls at a column and C does not."""
  return "".join(b for b in alleles(a) if b not in alleles(c))


def far_sides(junctions, pos, window=WINDOW):
  """The junctions whose deleted stretch holds pos within window
  columns of one of its ends: (far column, reads, offset), with offset
  the column's place inside the stretch counted from that end (1 for
  the first deleted column)."""
  out = []
  for start, end, reads in junctions:
    if start is None or end is None or not start <= pos <= end:
      continue
    n = end - start + 1
    left, right = pos - start + 1, end - pos + 1
    if left <= right and left <= window:
      out.append((pos + n, reads, left))
    elif right < left and right <= window:
      out.append((pos - n, reads, right))
  return out


def vote(seq, sides, shift=0):
  """The base the misaligned reads would bring: the base of the
  consensus at the far side of each junction, weighted by its reads
  (None without a junction or outside the consensus)."""
  votes = {}
  for far, reads, _ in sides:
    q = far + shift
    if 1 <= q <= len(seq) and seq[q - 1] in "ACGT":
      votes[seq[q - 1]] = votes.get(seq[q - 1], 0) + reads
  if not votes:
    return None
  return max(sorted(votes), key=votes.get)


def composition(seq):
  """The share of each base among the called bases of seq."""
  called = [b for b in seq if b in "ACGT"]
  return {b: called.count(b) / len(called) if called else 0.0
          for b in "ACGT"}


def chance(bases, comp):
  """The chance that an unrelated base is one of bases."""
  return sum(comp[b] for b in set(bases))


def test_column(seq, junctions, pos, a, c, window=WINDOW):
  """The signature of one column of A: a dict with the bases A adds,
  the junctions near it, the base they predict, whether it fits, the
  chance of a fit by composition and with the far side shifted, and
  the same for the bases C adds (a control: C has no read across a
  junction)."""
  add_a, add_c = added(a, c), added(c, a)
  sides = far_sides(junctions, pos, window)
  out = {"added_a": add_a, "added_c": add_c, "junctions_near": len(sides),
         "junction_reads_near": sum(r for _, r, _ in sides),
         "offset": min((o for _, _, o in sides), default=""),
         "predicted": "", "fits_a": "", "fits_c": "",
         "chance_composition": "", "chance_shifted": ""}
  if not sides:
    return out
  pred = vote(seq, sides)
  if pred is None:
    return out
  comp = composition(seq)
  out["predicted"] = pred
  if add_a:
    out["fits_a"] = pred in add_a
    out["chance_composition"] = round(chance(add_a, comp), 4)
    shifted = [vote(seq, sides, d) for d in SHIFTS]
    shifted = [p for p in shifted if p is not None]
    if shifted:
      out["chance_shifted"] = round(
          sum(p in add_a for p in shifted) / len(shifted), 4)
  if add_c:
    out["fits_c"] = pred in add_c
  return out
