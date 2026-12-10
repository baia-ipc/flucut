# (c) 2026 Giorgio Gonnella
"""The truth tables of a simulation.

truth.tsv.gz has a line for each read: name, segment, kind, strand, the
origin of each base (labels), barcode, number of amplicons and category
(the category flucut should give the read: terminal_5p, internal_5p,
internal_3p, fragment or unplaced_fragment).

ends.tsv.gz has a line for each end of each read, 5p (the Uni12 end of
the amplicon) and 3p (the Uni13 end), whatever the strand of the read:
  origin     terminal, internal or no primer (fewer than 6 primer bases
             left; flucut's names)
  site       0-based start on the plus strand of the segment of the
             template bases the primer replaces (the terminus window
             at a terminal end), or . without a primer
  position   the first base of the segment after a 5p primer, the last
             before a 3p primer (1-based, plus strand): where flucut
             should place the end
  distance   bases between the site and the terminus (0 if terminal)
  mismatches primer against template at an internal site, else .
  tail       the tail of the primer (none if untailed)
  kept       primer bases (not of the tail) left in the read
"""

import gzip
import os

TRUTH_COLUMNS = ["read", "segment", "kind", "strand", "labels", "barcode",
                 "amplicons", "category"]
ENDS_COLUMNS = ["read", "end", "origin", "site", "position", "distance",
                "mismatches", "tail", "kept"]
NO_PRIMER = "no primer"


def end_row(read, end, pair, length):
  """The ends.tsv.gz line of an End of a read of a segment of <length>."""
  site = end.site
  if end.origin == NO_PRIMER:
    return [read, end.end, end.origin, ".", ".", ".", ".",
            end.tail or "none", end.kept]
  if end.end == "5p":
    start = site.start if site else 0
    position = start + (site.length if site else pair.left_len) + 1
  else:
    start = site.start if site else length - pair.right_len
    position = start
  return [read, end.end, end.origin, start, position,
          site.distance if site else 0,
          site.mismatches if site else ".", end.tail or "none", end.kept]


def ends_text(read, ends, pair, length):
  return "".join("\t".join(map(str, end_row(read, e, pair, length))) + "\n"
                 for e in ends)


def write_tables(outdir, records):
  """Write reads.fastq.gz, truth.tsv.gz and ends.tsv.gz from records of
  (fastq text, truth line, ends lines)."""
  with gzip.open(os.path.join(outdir, "reads.fastq.gz"), "wt") as fq, \
       gzip.open(os.path.join(outdir, "truth.tsv.gz"), "wt") as truth, \
       gzip.open(os.path.join(outdir, "ends.tsv.gz"), "wt") as ends:
    truth.write("\t".join(TRUTH_COLUMNS) + "\n")
    ends.write("\t".join(ENDS_COLUMNS) + "\n")
    for fastq, truth_line, ends_lines in records:
      fq.write(fastq)
      truth.write(truth_line)
      ends.write(ends_lines)
