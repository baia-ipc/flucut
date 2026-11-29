"""The codon that follows a conserved peptide (the anchor) in a
consensus, found by translating the plain consensus in its three frames:
for example the codon after the fusion peptide motif GLFGA of the
haemagglutinin."""

from studylib.orf import translate as codon_aa


def translate(seq):
  return "".join(codon_aa(seq[i:i + 3]) for i in range(0, len(seq) - 2, 3))


def site(plain, anchor):
  """1-based position of the first base of the codon after the anchor,
  or None."""
  for frame in range(3):
    protein = translate(plain[frame:])
    k = protein.find(anchor)
    if k >= 0:
      return frame + 3 * (k + len(anchor)) + 1
  return None


def codons(run, segment, anchor):
  """The codon in the plain and in the amended consensus of an IrmaRun,
  its position and depth ("" where the segment or the anchor is
  missing)."""
  plain, amended = run.plain(segment), run.amended(segment)
  p = site(plain, anchor) if plain else None
  if not p:
    return {"position": "", "plain": "", "amended": "", "depth": ""}
  cov = run.coverage(segment).get(p)
  return {"position": p, "plain": plain[p - 1:p + 2],
          "amended": amended[p - 1:p + 2] if amended else "",
          "depth": cov[0] if cov else ""}
