# (c) 2026 Giorgio Gonnella
"""Where a simulated read pair comes from, and what it holds.

The names ReSeq gives a pair (reseq_run.py) say where each read starts on
its amplicon, and the CIGAR of the read says how far it goes, so the
origin of a pair is read, not searched. Positions are 0-based, the end
excluded, on the plus strand of the amplicon as the simulation made it.

A pair contains the left (right) primer if its reads cover at least
MIN_KEPT bases of that primer which are not its tail, as truth.py counts
the primer bases of a read end.
"""

import re

from .amplicon import MIN_KEPT

PAIR_COLUMNS = [
    "pair", "amplicon", "segment", "kind", "category", "start", "end",
    "strand1", "start1", "end1", "start2", "end2", "length1", "length2",
    "left_primer", "left_tail", "right_primer", "right_tail", "contains",
    "adapter1", "adapter2"]


def parse_header(header):
  """The 5' end of read 1, the contig, the 5' end of read 2 and the
  CIGAR of the read, from a ReSeq header."""
  name, _, rest = header.partition(" ")
  fields = name.lstrip("@").split(":")
  return int(fields[1]), fields[2], int(fields[3]), rest.split(" ")[0]


def read_ops(cigar, reverse):
  """The (length, operation) of a CIGAR in the order the read is read
  from its 5' end: the CIGAR runs along the amplicon, so a reverse read
  follows it backwards."""
  ops = [(int(n), op) for n, op in re.findall(r"(\d+)([MIDNSHX=])", cigar)]
  return ops[::-1] if reverse else ops


def ref_span(cigar, read_bases, reverse):
  """The bases of the amplicon covered by the first <read_bases> bases of
  a read."""
  span, left = 0, read_bases
  for n, op in read_ops(cigar, reverse):
    if left == 0:
      break
    if op in "DN":
      span += n
      continue
    used = min(n, left)
    left -= used
    span += used if op in "M=X" else 0
  return span


def clipped_bases(cigar, read_bases, reverse):
  """The bases among the first <read_bases> of a read which the CIGAR
  clips (S, H): ReSeq reads on into the adapter of a short fragment."""
  clipped, left = 0, read_bases
  for n, op in read_ops(cigar, reverse):
    if op in "DN":
      continue
    used = min(n, left)
    left -= used
    clipped += used if op in "SH" else 0
  return clipped


def read_interval(five_prime, reverse, cigar, length):
  """(start, end) on the amplicon of a read of <length> bases kept."""
  span = ref_span(cigar, length, reverse)
  if reverse:
    return five_prime - span, five_prime
  return five_prime - 1, five_prime - 1 + span


def covered_bases(labels, intervals):
  """What the reads cover at the two ends of an amplicon: the primer
  bases (p, i) and tail bases (t) at the left and at the right."""
  if "T" not in labels:
    return 0, 0, 0, 0
  first, last = labels.index("T"), labels.rindex("T")
  seen = set()
  for start, end in intervals:
    seen.update(range(max(start, 0), min(end, len(labels))))
  left_p = left_t = right_p = right_t = 0
  for i in seen:
    if i < first:
      left_p += labels[i] in "pi"
      left_t += labels[i] == "t"
    elif i > last:
      right_p += labels[i] in "pi"
      right_t += labels[i] == "t"
  return left_p, left_t, right_p, right_t


def which_primers(left, right):
  if left >= MIN_KEPT and right >= MIN_KEPT:
    return "both"
  if left >= MIN_KEPT:
    return "left"
  return "right" if right >= MIN_KEPT else "none"


def pair_row(name, contig, rec1, rec2, length1, length2):
  """The pairs.tsv.gz fields of a pair of ReSeq records, whose reads are
  kept for <length1> and <length2> bases."""
  p1, amplicon, p2, cigar1 = parse_header(rec1[0])
  cigar2 = parse_header(rec2[0])[3]
  reverse1 = p1 > p2
  s1, e1 = read_interval(p1, reverse1, cigar1, length1)
  s2, e2 = read_interval(p2, not reverse1, cigar2, length2)
  labels = contig.amp.labels
  counts = covered_bases(labels, [(s1, e1), (s2, e2)])
  if contig.amp.kind == "dimer":
    counts = (0, 0, 0, 0)
  return [name, amplicon, contig.segment, contig.amp.kind,
          contig.amp.category, min(s1, s2), max(e1, e2),
          "-" if reverse1 else "+", s1, e1, s2, e2, length1, length2,
          *counts[:2], *counts[2:], which_primers(counts[0], counts[2]),
          clipped_bases(cigar1, length1, reverse1),
          clipped_bases(cigar2, length2, not reverse1)]
