"""The standard genetic code, and the main reading frame of a segment
(its longest open reading frame, ATG to stop)."""

CODE = {}
for _i, _a in enumerate("TCAG"):
  for _j, _b in enumerate("TCAG"):
    for _k, _c in enumerate("TCAG"):
      CODE[_a + _b + _c] = \
          "FFLLSSSSYY**CC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRR" \
          "VVVVAAAADDEEGGGG"[16 * _i + 4 * _j + _k]


def translate(codon):
  return CODE.get(codon, "X")


def longest_orf(seq):
  """(start, end) of the longest ATG-to-stop frame, 0-based, end
  exclusive (the stop included)"""
  best = (0, 0)
  for frame in range(3):
    start = None
    for i in range(frame, len(seq) - 2, 3):
      codon = seq[i:i + 3]
      if start is None and codon == "ATG":
        start = i
      elif start is not None and CODE.get(codon) == "*":
        if i + 3 - start > best[1] - best[0]:
          best = (start, i + 3)
        start = None
  return best
