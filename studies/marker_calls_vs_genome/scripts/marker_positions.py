"""Where each marker of a genome lies on its segment.

Reads the genome alone, with the finder of genome_truth.py: the first and
the last base (counted from 1 on the segment) of what flucut reads for the
marker, that is the window beside the anchor; for the stretch between two
anchors (NA-stalk), from the first base of the first anchor to the last
base of the second; for the cleavage site, the bases that code for its
residues.

Command line (the arguments of genome_truth.py):

  python marker_positions.py <markers.yaml> <positions.tsv> <lengths.tsv> \
      <virus> <sample>=<genome.fasta>...

writes a row per sample and marker found in the genome: sample, marker,
segment, start, end, and a row per sample and segment in lengths.tsv:
sample, segment, length. A marker that is not placeable has no row. Of
influenza B genomes no marker is placeable.
"""

import sys

from genome_truth import (load_definitions, place, read_fasta,
                          segment_sequences, window_start, pattern_tokens)


def marker_span(seq, marker):
  """(start, end) of the marker on the segment, from 1; None if the
  marker is not placeable."""
  pos, _, _ = place(seq, marker["anchor"])
  if pos is None:
    return None
  if marker["kind"] == "span":
    second, _, _ = place(seq, marker["anchor2"], pos + 3)
    if second is None:
      return None
    return pos + 1, second + 3 * len(pattern_tokens(marker["anchor2"]))
  begin = window_start(marker, pos, marker["anchor"])
  if begin < 0:
    return None
  return begin + 1, begin + marker["window"]


def cleavage_span(seq, site):
  """(start, end) of the cleavage site on the HA, from 1."""
  pos, _, _ = place(seq, site["fusion_peptide"])
  if pos is None or pos - site["site_nt"] < 0:
    return None
  return pos - site["site_nt"] + 1, pos


def genome_spans(fasta, markers, site):
  """[(marker, segment, start, end)] of the markers found in a genome."""
  segments = segment_sequences(read_fasta(fasta))
  found = []
  for marker in markers:
    seq = segments.get(marker["segment"])
    span = marker_span(seq, marker) if seq else None
    if span:
      found.append((marker["marker"], marker["segment"], *span))
  seq = segments.get(4)
  span = cleavage_span(seq, site) if seq else None
  if span:
    found.append(("cleavage-site", 4, *span))
  return found


def write_positions(path, markers, site, virus, genomes):
  with open(path, "w") as out:
    out.write("sample\tmarker\tsegment\tstart\tend\n")
    if virus == "B":
      return
    for sample, fasta in genomes:
      for marker, segment, start, end in genome_spans(fasta, markers, site):
        out.write(f"{sample}\t{marker}\t{segment}\t{start}\t{end}\n")


def write_lengths(path, genomes):
  with open(path, "w") as out:
    out.write("sample\tsegment\tlength\n")
    for sample, fasta in genomes:
      segments = segment_sequences(read_fasta(fasta))
      for number in sorted(segments):
        out.write(f"{sample}\t{number}\t{len(segments[number])}\n")


def main(argv):
  if len(argv) < 5:
    sys.exit(__doc__)
  markers, site = load_definitions(argv[0])
  genomes = [a.split("=", 1) for a in argv[4:]]
  write_positions(argv[1], markers, site, argv[3], genomes)
  write_lengths(argv[2], genomes)


if __name__ == "__main__":
  main(sys.argv[1:])
