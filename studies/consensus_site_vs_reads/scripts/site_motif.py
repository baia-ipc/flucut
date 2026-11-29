"""A site of a coding sequence, found by the peptide that follows it.

The site measured is given by the settings: a short peptide that begins
directly after it (the anchor), how many residues of each side belong to
the motif, and how many codons before the anchor are the site proper. The
anchor is conserved and lies outside the site, so it can be found even
when the site itself is wrong.

A motif is written as <residues before>|<anchor>, e.g.
NSPQRERRRKR|GLFGAIAG.

Whether the reading frame is broken is decided by the frame alone: the
open reading frame starts at the first ATG that opens a long stop-free
frame, and in an intact sequence the distance from it to the first base
of the anchor is a multiple of three. One or two bases more or less means
the sequence gained or lost bases in between.
"""

CODE = {}
_B = "TCAG"
_AA = "FFLLSSSSYY**CC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG"
for _i, _a in enumerate(_B):
  for _j, _b in enumerate(_B):
    for _k, _c in enumerate(_B):
      CODE[_a + _b + _c] = _AA[16 * _i + 4 * _j + _k]


def translate(seq):
  return "".join(CODE.get(seq[i:i + 3].upper(), "X")
                 for i in range(0, len(seq) - 2, 3))


class Site:
  """Where the site is in a sequence, and how its motif reads."""

  def __init__(self, conf):
    self.label = conf["label"]
    self.segment = int(conf["segment"])
    self.gene = conf["gene"]
    self.anchor = conf["anchor"]
    self.anchor_residues = int(conf["anchor_residues"])
    self.motif_residues = int(conf["motif_residues"])
    self.codons = int(conf["codons"])
    self.min_orf_codons = int(conf["min_orf_codons"])
    self.basic = set(conf["basic_residues"])
    self.multibasic_min = int(conf["multibasic_min"])
    self.multibasic_window = int(conf["multibasic_window"])
    self.up_nt = 3 * self.motif_residues
    self.down_nt = 3 * self.anchor_residues
    self.site_nt = 3 * self.codons

  def anchor_start(self, sequence):
    """1-based position of the first base of the anchor, or None where
    the anchor is not in the sequence."""
    if not sequence:
      return None
    for frame in range(3):
      protein = translate(sequence[frame:])
      k = protein.find(self.anchor)
      if k >= 0:
        return frame + 3 * k + 1
    return None

  def orf_start(self, sequence):
    """1-based position of the start codon: the first ATG that opens a
    stop-free frame of at least min_orf_codons codons."""
    if not sequence:
      return None
    s = sequence.upper()
    for i in range(len(s) - 3 * self.min_orf_codons):
      if s[i:i + 3] != "ATG":
        continue
      if "*" not in translate(s[i:i + 3 * self.min_orf_codons]):
        return i + 1
    return None

  def frame_shift(self, sequence, start):
    """Bases gained (1) or lost (2, i.e. -1) between the start codon and
    the anchor; 0 when the frame is intact, None when an end is
    missing."""
    orf = self.orf_start(sequence)
    if orf is None or start is None:
      return None
    return (start - orf) % 3

  def motif_at(self, sequence, start):
    """The motif of a sequence whose anchor begins at `start` (1-based),
    as (nucleotides, amino acids), or (None, None) where the sequence
    does not reach far enough."""
    if start is None or start - 1 < self.up_nt \
       or len(sequence) < start - 1 + self.down_nt:
      return None, None
    up = sequence[start - 1 - self.up_nt:start - 1].upper()
    down = sequence[start - 1:start - 1 + self.down_nt].upper()
    return up + down, translate(up) + "|" + translate(down)

  def shifted_reading(self, sequence, start):
    """The same residues read in the frame before the shift: what the
    motif would be if the anchor were the shifted part."""
    shift = self.frame_shift(sequence, start)
    if not shift:
      return ""
    first = start - 1 - self.up_nt - shift
    if first < 0:
      return ""
    return translate(sequence[first:first + self.up_nt + 3])

  def reading(self, aa_motif, nt_motif, shift):
    """How the motif reads: truncated, frameshifted, ambiguous,
    multibasic, monobasic or other."""
    if not aa_motif:
      return "truncated"
    if shift or "*" in aa_motif:
      return "frameshifted"
    if nt_motif and set(nt_motif) - set("ACGT"):
      return "ambiguous"
    before = aa_motif.split("|")[0]
    if "X" in before or before[-1] not in self.basic:
      return "other"
    if self.is_multibasic(before):
      return "multibasic"
    return "monobasic"

  def is_multibasic(self, residues):
    """Whether a run of residues ends in a multibasic site."""
    if not residues or residues[-1] not in self.basic:
      return False
    window = residues[-self.multibasic_window:]
    return sum(1 for a in window if a in self.basic) >= self.multibasic_min

  def basic_run(self, aa_motif):
    """Length of the run of basic residues that ends the first part of a
    motif."""
    if not aa_motif:
      return 0
    n = 0
    for a in reversed(aa_motif.split("|")[0]):
      if a not in self.basic:
        break
      n += 1
    return n

  def site_residues(self, aa_motif):
    """The residues of the site proper: the last `codons` of the part
    before the anchor."""
    if not aa_motif:
      return ""
    return aa_motif.split("|")[0][-self.codons:]


def stops(aa_motif):
  return (aa_motif or "").count("*")
