"""The value of every marker of a genome, read from the genome alone.

An independent reader: it does not use flucut. It translates a segment
in three frames, finds the peptide beside a marker (its anchor, from
metadata/markers.yaml) and takes the window as docs/manual/markers.rst
describes it. The expected value of a marker is "not placeable" where the
anchor is absent (or found more than once) in the segment.

Command line:

  python genome_truth.py <markers.yaml> <out.tsv> <virus> \
      <sample>=<genome.fasta>...

writes a row per sample and marker: sample, marker, expected, placement
(exact, approximate with the one residue which differs, or none), note.
<virus> is A or B; the markers of influenza A are not placeable in B.
"""

import re
import sys

import yaml

NOT_PLACEABLE = "not placeable"
MAX_DIFFERENT = 1        # residues of an anchor allowed to differ
STOP = "*"
TERMINAL_RESIDUES = 4    # residues kept before the stop of a to_stop value

CODONS = {}
_BASES = "TCAG"
_AMINO = "FFLLSSSSYY**CC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG"
for _i, _a in enumerate(_AMINO):
  CODONS[_BASES[_i // 16] + _BASES[(_i // 4) % 4] + _BASES[_i % 4]] = _a


def translate(nt):
  """The residues of the whole codons of nt; X for a codon with an
  ambiguous base."""
  nt = nt.upper()
  return "".join(CODONS.get(nt[i:i + 3], "X")
                 for i in range(0, len(nt) - len(nt) % 3, 3))


def read_fasta(path):
  """[(header, sequence)] in file order."""
  records = []
  for line in open(path):
    line = line.strip()
    if line.startswith(">"):
      records.append([line[1:], []])
    elif line and records:
      records[-1][1].append(line)
  return [(h, "".join(s).upper()) for h, s in records]


def segment_sequences(records):
  """The sequence of each segment 1 to 8, by the word "segment N" of
  the header, else by the order of the records."""
  found = {}
  for number, (header, seq) in enumerate(records, 1):
    m = re.search(r"segment (\d)", header)
    found[int(m.group(1)) if m else number] = seq
  return found


def pattern_tokens(pattern):
  """The tokens of an anchor peptide: a residue, a . or a [class]."""
  return re.findall(r"\[[A-Z]+\]|[A-Z.]", pattern)


def token_matches(token, residue):
  if residue == STOP:
    return False
  if token == ".":
    return True
  if token.startswith("["):
    return residue in token
  return residue == token


def anchor_hits(seq, pattern, start=0, max_different=0):
  """[(position in bases, residues differing)] of the anchor in the
  three frames from `start`, the best differing-count first."""
  tokens = pattern_tokens(pattern)
  hits = []
  for frame in range(3):
    pos = start + (frame - start) % 3
    protein = translate(seq[pos:])
    for i in range(len(protein) - len(tokens) + 1):
      window = protein[i:i + len(tokens)]
      different = sum(not token_matches(t, r)
                      for t, r in zip(tokens, window))
      if different <= max_different and STOP not in window:
        hits.append((pos + 3 * i, different))
  return sorted(hits, key=lambda h: (h[1], h[0]))


def place(seq, pattern, start=0):
  """(position, differing, note): the one place of the anchor; exact
  first, else the best unique match with at most MAX_DIFFERENT residues
  differing. The position is None where it is not placeable."""
  exact = anchor_hits(seq, pattern, start)
  if len(exact) == 1:
    return exact[0][0], 0, ""
  if len(exact) > 1:
    return None, 0, "the anchor is found %d times" % len(exact)
  near = anchor_hits(seq, pattern, start, MAX_DIFFERENT)
  if not near:
    return None, 0, "the anchor is absent"
  if len(near) > 1 and near[1][1] == near[0][1]:
    return None, 0, "the anchor matches %d places equally" % len(near)
  return near[0][0], near[0][1], ""


def window_start(marker, pos, pattern):
  """First base of the window: before the anchor for a negative offset,
  else after its last base."""
  offset = marker["offset"]
  if offset < 0:
    return pos + offset
  return pos + 3 * len(pattern_tokens(pattern)) + offset


def value_residues(seq, marker, begin):
  return translate(seq[begin:begin + marker["window"]]), ""


def _before_the_stop(protein):
  """(residues before the first stop, or None where there is no stop, or
  an ambiguity code lies before it: the code may be the stop)."""
  if STOP not in protein:
    return None, "no stop codon within the window"
  before = protein[:protein.index(STOP)]
  if "X" in before:
    return None, "ambiguity code before the stop codon"
  return before, ""


def value_to_stop(seq, marker, begin):
  before, note = _before_the_stop(
      translate(seq[begin:begin + marker["window"]]))
  if before is None:
    return None, note
  return before[-TERMINAL_RESIDUES:] + STOP, ""


def value_frame_length(seq, marker, begin):
  before, note = _before_the_stop(
      translate(seq[begin:begin + marker["window"]]))
  if before is None:
    return None, note
  return str(len(before)), ""


def value_span(seq, marker, pos):
  second, _, note = place(seq, marker["anchor2"], pos + 3)
  if second is None:
    return None, "second anchor: " + note
  return str(second - pos), ""


def marker_value(seq, marker):
  """(expected value or None, placement, note) of one marker."""
  pos, different, note = place(seq, marker["anchor"])
  if pos is None:
    return None, "none", note
  placement = "exact" if different == 0 else "approximate %d" % different
  if marker["kind"] == "span":
    value, note = value_span(seq, marker, pos)
  else:
    begin = window_start(marker, pos, marker["anchor"])
    if begin < 0:
      return None, placement, "the window starts before the segment"
    reader = {"residues": value_residues, "to_stop": value_to_stop,
              "frame_length": value_frame_length}[marker["kind"]]
    value, note = reader(seq, marker, begin)
  return value, placement, note


def cleavage_value(seq, site):
  """The residues directly before the fusion peptide of the HA, as many
  as the site is long."""
  pos, different, note = place(seq, site["fusion_peptide"])
  if pos is None:
    return None, "none", note
  begin = pos - site["site_nt"]
  if begin < 0:
    return None, "none", "the site starts before the segment"
  placement = "exact" if different == 0 else "approximate %d" % different
  return translate(seq[begin:pos]), placement, ""


def load_definitions(path):
  """(markers, cleavage site) of metadata/markers.yaml."""
  records = yaml.safe_load(open(path))
  markers = [r for r in records if "marker" in r]
  site = [r for r in records if r.get("site") == "cleavage"][0]
  return markers, site


def determinate(value, note):
  """(value, note) with the value dropped where it holds an ambiguity
  code (X): such a value is not a true value of the genome."""
  if value is not None and "X" in value:
    return None, "ambiguity code in the sequence"
  return value, note


def genome_rows(sample, fasta, markers, site, virus="A"):
  """[sample, marker, expected, placement, note] for the markers and the
  cleavage site of one genome. The markers are those of influenza A: of
  an influenza B genome they are not placeable."""
  segments = segment_sequences(read_fasta(fasta))
  rows = []
  for marker in markers:
    seq = segments.get(marker["segment"])
    if virus == "B":
      value, placement, note = None, "none", "markers of influenza A"
    elif seq is None:
      value, placement, note = None, "none", "no such segment"
    else:
      value, placement, note = marker_value(seq, marker)
      value, note = determinate(value, note)
    rows.append([sample, marker["marker"], value or NOT_PLACEABLE,
                 placement, note])
  seq = segments.get(4)
  value, placement, note = (cleavage_value(seq, site) if seq else
                            (None, "none", "no HA"))
  value, note = determinate(value, note)
  rows.append([sample, "cleavage-site", value or NOT_PLACEABLE,
               placement, note])
  return rows


def main(argv):
  if len(argv) < 4:
    sys.exit(__doc__)
  markers, site = load_definitions(argv[0])
  with open(argv[1], "w") as out:
    out.write("sample\tmarker\texpected\tplacement\tnote\n")
    for arg in argv[3:]:
      sample, fasta = arg.split("=", 1)
      for row in genome_rows(sample, fasta, markers, site, argv[2]):
        out.write("\t".join(row) + "\n")


if __name__ == "__main__":
  main(sys.argv[1:])
