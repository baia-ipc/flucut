# (c) 2026 Giorgio Gonnella
"""The primers of the amplicon schemes, and what a primer pair is.

A primer is ordered 5' to 3' as a tail (bases which are not those of
the segment) and then the bases of the segment at that end. The
primers of influenza A are the same in every segment; those of
influenza B (the IBV-GA2 cocktail) differ by segment. They are the
primers built into flucut, see src/seq/primers/primers.h.
"""

import collections

from Bio.Seq import reverse_complement

UNI12 = "AGCRAAAGCAGG"
MBT_TAIL = "ACGCGTGATC"
UNI13 = "AGTAGAAACAAGG"
# the tails of the other protocols of influenza A (metadata/primers.yaml)
OPTI_TAIL = "GTTACGCGCC"
INF_TAIL_LEFT = "GGGGGG"
INF_TAIL_RIGHT = "CGGGTTATT"

# The primer pair of influenza A of each protocol (--scheme-a), named
# as the schemes of flucut: the primer of the left end and that of the
# right end, each with the length of its tail. The fourth base of the
# left terminus is R, drawn in each read, as the two primers of the
# left end of opti and uni-inf (A and G there) and the degenerate ones
# of uni12-mbt13 and mbt give.
PRIMERS_A = {
  "uni12-mbt13": ((UNI12, 0), (MBT_TAIL + UNI13, len(MBT_TAIL))),
  "mbt": ((MBT_TAIL + UNI12, len(MBT_TAIL)),
          (MBT_TAIL + UNI13, len(MBT_TAIL))),
  "opti": ((OPTI_TAIL + UNI12, len(OPTI_TAIL)),
           (OPTI_TAIL + UNI13, len(OPTI_TAIL))),
  "uni-inf": ((INF_TAIL_LEFT + UNI12, len(INF_TAIL_LEFT)),
              (INF_TAIL_RIGHT + UNI13, len(INF_TAIL_RIGHT))),
  "uni": ((UNI12, 0), (UNI13, 0)),
}

# The primers of each segment, by type of influenza: the primer of the
# left end of an amplicon and the primer of its right end, each as it is
# ordered (5' -> 3'), with the length of its 5' tail (the rest is the
# sequence of the segment at that end). They are the primers built into
# flucut, see src/seq/primers/primers.h.
#
# Influenza A has one pair for every segment; the pairs of influenza B
# (the IBV-GA2 cocktail) each serve one or two segments, and the
# segments are numbered in the numbering of their type (influenza B
# numbers PB1 1 and PB2 2). The M segment of influenza B has two
# primers of the left end in the cocktail; the first is used here.
PRIMERS = {
  "a": {n: PRIMERS_A["uni12-mbt13"] for n in range(1, 9)},
  "b": {
      1: (("GGGGGGAGCAGAAGCGGAGC", 6),
          ("CCGGGTTATTAGTAGAAACACGAGC", 10)),       # PB1
      2: (("GGGGGGAGCAGAAGCGGAGC", 6),
          ("CCGGGTTATTAGTAGAAACACGAGC", 10)),       # PB2
      3: (("GGGGGGAGCAGAAGCGGTGC", 6),
          ("CCGGGTTATTAGTAGAAACACGTGC", 10)),       # PA
      4: (("GGGGGGAGCAGAAGCAGAGC", 6),
          ("CCGGGTTATTAGTAGTAACAAGAGC", 10)),       # HA
      5: (("GGGGGGAGCAGAAGCACAGC", 6),
          ("CCGGGTTATTAGTAGAAACAACAGC", 10)),       # NP
      6: (("GGGGGGAGCAGAAGCAGAGC", 6),
          ("CCGGGTTATTAGTAGTAACAAGAGC", 10)),       # NA
      7: (("GGGGGGAGCAGAAGCACGCACTT", 6),
          ("CCGGGTTATTAGTAGAAACAACGCACTT", 10)),    # M
      8: (("GGGGGGAGCAGAAGCAGAGGATT", 6),
          ("CCGGGTTATTAGTAGTAACAAGAGGATT", 10)),    # NS
  },
}
IUPAC = {"R": "AG", "N": "ACGT"}


def matches(p, b):
  """A primer base (possibly degenerate) matches a template base."""
  return b in IUPAC.get(p, p)


def resolve(primer, rng):
  """A copy of a degenerate primer, as one molecule of the mix."""
  return "".join(rng.choice(IUPAC[c]) if c in IUPAC else c for c in primer)


# The primers of a segment as a read holds them. <left> is the left
# primer as it starts a read of the plus strand, <right> the right
# primer as it ends it (its reverse complement); the labels give the
# origin of each base (t tail, p the sequence of the segment). The tails
# are written 5' to 3' as ordered; <left_len> and <right_len> are the
# lengths of the segment bases under each primer.
Pair = collections.namedtuple(
    "Pair", "left left_labels right right_labels left_len right_len "
            "left_tail right_tail")


def parse_right_tails(spec):
  """The tails of the right primer drawn for each amplicon, from
  <tail>:<weight>,... where <tail> is a sequence, `none` or `scheme`
  (the tail of the primer scheme); None if the spec is empty."""
  if not spec:
    return None
  tails, weights = [], []
  for item in spec.split(","):
    tail, _, weight = item.partition(":")
    tails.append(tail.upper() if tail not in ("none", "scheme") else tail)
    weights.append(float(weight or 1))
  return tails, weights


def pair_of(primers, number, right_tail=None):
  """The primers of a segment as a Pair. <right_tail> replaces the tail
  of the right primer by a sequence ("" for none)."""
  (left, left_tail), (right, right_tail_len) = primers[number]
  if right_tail is not None:
    right = right_tail + right[right_tail_len:]
    right_tail_len = len(right_tail)
  left_labels = "t" * left_tail + "p" * (len(left) - left_tail)
  right_labels = "p" * (len(right) - right_tail_len) + "t" * right_tail_len
  return Pair(left, left_labels, reverse_complement(right), right_labels,
              len(left) - left_tail, len(right) - right_tail_len,
              left[:left_tail], right[:right_tail_len])
