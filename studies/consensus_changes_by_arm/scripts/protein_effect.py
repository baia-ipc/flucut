# (c) 2026 Giorgio Gonnella
"""What an insertion or a deletion in a consensus does to the protein it
codes for: the reading frame, and whether a stop codon appears before the
stop codon of the consensus without it.

The coding sequence is the longest open reading frame of the consensus
without the change (from an ATG to the next stop codon). A codon that holds
an N or an ambiguity code is not a stop.
"""

STOPS = {"TAA", "TAG", "TGA"}

# residues of the main protein of each segment of influenza A (HA, NA, M1
# and NS1 vary a little between subtypes)
PROTEIN_RESIDUES = {"PB2": 759, "PB1": 757, "PA": 716, "HA": 560, "NP": 498,
                    "NA": 450, "MP": 252, "NS": 230}
COMPLETE = 0.85  # the reading frame of a consensus is complete when its
                 # longest open reading frame has this share of the residues


def complete_frame(gene, residues):
  """Whether an open reading frame of <residues> is the main protein of
  <gene>: `complete`, else `incomplete` ('' when there is no frame)."""
  if residues == "" or gene not in PROTEIN_RESIDUES:
    return ""
  return "complete" if residues >= COMPLETE * PROTEIN_RESIDUES[gene] \
      else "incomplete"


def orf_span(seq):
  """(start, stop) of the main reading frame of <seq>: the longest run of
  codons without a stop codon, in any of the three frames. Where a stop
  codon comes before the run, it starts at its first ATG (a run without one
  is not a coding sequence); a run that begins at the start of the sequence
  starts there, as a consensus can lack its 5' end. <stop> is the index of
  the stop codon that ends the run (None if the sequence ends first);
  (None, None) when there is no run."""
  best = (None, None, 0)
  for frame in range(3):
    begin, after_stop = frame, False
    for i in list(range(frame, len(seq) - 2, 3)) + [None]:
      if i is not None and seq[i:i + 3] not in STOPS:
        continue
      end = len(seq) - (len(seq) - begin) % 3 if i is None else i
      start = begin
      if after_stop:
        atg = [j for j in range(begin, end, 3) if seq[j:j + 3] == "ATG"]
        start = atg[0] if atg else None
      if start is not None and end - start > best[2]:
        best = (start, i, end - start)
      if i is not None:
        begin, after_stop = i + 3, True
  return best[0], best[1]


def first_stop(seq, start):
  """The index of the first stop codon in frame from <start>, or None."""
  for i in range(start, len(seq) - 2, 3):
    if seq[i:i + 3] in STOPS:
      return i
  return None


def effect(seq, position, deleted, inserted=""):
  """The effect of removing <deleted> bases of <seq> from index <position>
  and putting <inserted> in their place.

  Returns (frame, stop, before, after): frame is `in frame` or `shifts
  frame`, or `outside` when the change lies outside the coding sequence
  (then the rest is empty); stop is `premature stop` if a stop codon in the
  frame of the start codon comes before where the stop codon of <seq> has
  moved to, else `no new stop`; before and after are the residues of the
  protein before the change and up to the first stop codon (or the end of
  the sequence) after it."""
  start, stop = orf_span(seq)
  if start is None:
    return "outside", "", "", ""
  end = stop + 3 if stop is not None else len(seq)
  if position + deleted <= start or position >= end:
    return "outside", "", "", ""
  new = seq[:position] + inserted + seq[position + deleted:]
  shift = len(inserted) - deleted
  frame = "in frame" if shift % 3 == 0 else "shifts frame"
  found = first_stop(new, start)
  moved = stop + shift if stop is not None else None
  early = found is not None and (moved is None or found < moved)
  last = found if found is not None else len(new)
  return (frame, "premature stop" if early else "no new stop",
          (end - start) // 3 - (1 if stop is not None else 0),
          (last - start) // 3)
