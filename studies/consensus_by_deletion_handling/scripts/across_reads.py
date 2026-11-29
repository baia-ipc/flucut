"""The reads of IRMA's alignment that run across a deletion junction at a
consensus column.

IRMA aligns a read with an internal deletion by one of its flanks and
soft-clips the other; the aligned flank can run on a few bases past the
junction before the clip, and those bases are the first bases of the
other flank. Such a read is recognised at a column p by its alignment:
it stops at most WINDOW columns after p and is soft-clipped there by at
least MIN_CLIP bases (or starts at most WINDOW columns before p after
such a clip), and the first MIN_CLIP clipped bases are found on the
consensus at least MIN_JUMP columns away, in the direction of the clip.
The base the read would have at p if it followed the far side is the
consensus base as many columns before (after) the place of the clip as
the read has bases between p and the clip.
"""

import edlib

WINDOW = 60      # columns between the column and the end of the alignment
MIN_CLIP = 20    # clipped bases, located on the consensus
MAX_EDITS = 4    # edits allowed when locating them
MIN_JUMP = 50    # columns between the end of the alignment and the clip
SOFT_CLIP = 4    # pysam CIGAR operation


def _locate(seq, cons):
  """0-based start of the best place of seq on cons (None if it is not
  found within MAX_EDITS, or found twice)."""
  r = edlib.align(seq, cons, mode="HW", task="locations", k=MAX_EDITS)
  if r["editDistance"] < 0 or len(r["locations"]) == 0:
    return None
  starts = {s for s, _ in r["locations"]}
  return min(starts) if max(starts) - min(starts) <= 2 else None


def _query_pos(read, ref0):
  """The read position aligned to the 0-based column ref0 (None at a
  deletion)."""
  for q, r in read.get_aligned_pairs():
    if r == ref0:
      return q
  return None


def across(read, cons, p):
  """If read runs across a junction at the 1-based column p: (its base
  at p, the far-side base); None otherwise."""
  ref0 = p - 1
  cig = read.cigartuples
  seq = read.query_sequence
  if not cig or seq is None:
    return None
  # the left flank runs on past its junction: alignment stops after p
  if (cig[-1][0] == SOFT_CLIP and cig[-1][1] >= MIN_CLIP
          and 0 <= read.reference_end - 1 - ref0 < WINDOW):
    clip_q = len(seq) - cig[-1][1]
    at = _locate(seq[clip_q:clip_q + MIN_CLIP], cons)
    if at is None or at - read.reference_end < MIN_JUMP:
      return None
    q = _query_pos(read, ref0)
    far0 = at - (clip_q - q) if q is not None else None
    return _bases(seq, q, far0, cons)
  # the right flank runs on before its junction: alignment starts before p
  if (cig[0][0] == SOFT_CLIP and cig[0][1] >= MIN_CLIP
          and 0 <= ref0 - read.reference_start < WINDOW):
    clip_q = cig[0][1]
    at = _locate(seq[clip_q - MIN_CLIP:clip_q], cons)
    if at is None:
      return None
    end = at + MIN_CLIP
    if read.reference_start - end < MIN_JUMP:
      return None
    q = _query_pos(read, ref0)
    far0 = end + (q - clip_q) if q is not None else None
    return _bases(seq, q, far0, cons)
  return None


def _bases(seq, q, far0, cons):
  base = "-" if q is None else seq[q]
  far = cons[far0] if far0 is not None and 0 <= far0 < len(cons) else ""
  return base, far


def column(bam, contig, cons, p, add_a):
  """At the 1-based column p: the reads across a junction, those of
  them carrying a base of add_a, and those carrying it as the base of
  their far side."""
  n = n_a = n_a_far = n_far = 0
  for read in bam.fetch(contig, p - 1, p):
    if read.is_secondary or read.is_unmapped:
      continue
    hit = across(read, cons, p)
    if hit is None:
      continue
    base, far = hit
    n += 1
    n_far += base == far
    if base in add_a:
      n_a += 1
      n_a_far += base == far
  return {"reads_across": n, "across_same_as_far": n_far,
          "across_with_a": n_a, "across_with_a_far": n_a_far}
