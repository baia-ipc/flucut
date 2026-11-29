"""Reading a cleavage site out of a nucleotide record.

flucut finds the cleavage site beside the fusion peptide that starts HA2.
The same is done here on a deposited haemagglutinin: the record is
translated in each frame, the fusion peptide is looked for, and the
residues in front of it are the site.

HA2 is located in a deposited record with a looser pattern than the one
flucut builds its anchor from. flucut must refuse a reference whose
fusion peptide is not the real one; here the opposite is wanted, since
the point is to compare the residues in front of it even when the record
is damaged there, and to say that it is.
"""

PATTERN = "G..GAIAG"
TOLERANT = "G..GA.AG"
# the residues of the site flucut prints
SITE_AA = 8
# how far in front of the peptide the residues are read, to see whether
# a basic run reaches further back than the residues printed
LOOK_BACK = 24

CODONS = {}
for _i, _first in enumerate("TCAG"):
  for _j, _second in enumerate("TCAG"):
    for _k, _third in enumerate("TCAG"):
      CODONS[_first + _second + _third] = (
          "FFLLSSSSYY**CC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAA"
          "DDEEGGGG")[_i * 16 + _j * 4 + _k]


def translate(seq: str) -> str:
  return "".join(CODONS.get(seq[i:i + 3], "X")
                 for i in range(0, len(seq) - len(seq) % 3, 3))


def sequence_of(path: str) -> str:
  """The bases of a FASTA file, in upper case."""
  parts = []
  with open(path) as f:
    for line in f:
      if not line.startswith(">"):
        parts.append(line.strip().upper())
  return "".join(parts)


def find(aa: str, pattern: str) -> int:
  """Where <pattern> matches in <aa> (a dot matches any residue), or
  -1."""
  for i in range(len(aa) - len(pattern) + 1):
    if all(p == "." or p == aa[i + k] for k, p in enumerate(pattern)):
      return i
  return -1


def site_of(seq: str) -> dict:
  """The residues in front of the fusion peptide of a record, with the
  peptide itself, whether it is intact, and why there is no site."""
  for pattern, intact in ((PATTERN, True), (TOLERANT, False)):
    for frame in range(3):
      aa = translate(seq[frame:])
      i = find(aa, pattern)
      if i < 0:
        continue
      if i < SITE_AA:
        return {"before": "", "peptide": "", "intact": intact,
                "why": "the site lies in front of the start"}
      return {"before": aa[max(0, i - LOOK_BACK):i],
              "peptide": aa[i:i + len(pattern)], "intact": intact,
              "why": ""}
  return {"before": "", "peptide": "", "intact": False,
          "why": "no fusion peptide in the record"}


def is_multibasic(aa: str) -> bool:
  """The reading a pathotype turns on: a basic residue at the end of the
  site and at least four in its last six."""
  if not aa or aa[-1] not in "RK":
    return False
  return sum(1 for c in aa[-6:] if c in "RK") >= 4


def basic(aa: str) -> int:
  return sum(1 for c in aa if c in "RK")
