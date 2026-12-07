# (c) 2026 Giorgio Gonnella
"""The amplicons of a genome as contigs for ReSeq, with their truth.

Each amplicon is made by the code of the Nanopore simulation (the
primers with their tails, the break, the internal priming), without
flanks or barcodes: ReSeq fragments the contigs as tagmentation does.
"""

import collections
import gzip
import os

from . import truth
from .simulate import one_amplicon, plan_internal

# amplicon: its name (a00001, ...), the segment it is of, the Amplicon
# (amplicon.py), the Pair of primers and the length of the segment
Contig = collections.namedtuple("Contig", "name segment amp pair length")


def build_contigs(setup, per_segment, rng):
  """<per_segment> amplicons of each segment of the setup (simulate.py)."""
  segments = setup.segments
  planned = plan_internal(segments, setup.args, per_segment * len(segments),
                          rng)
  contigs = []
  for seg in segments:
    # the internal amplicons count in the amplicons of their segment
    slots = planned.get(seg.name, [])
    slots = slots + [(None, None)] * max(0, per_segment - len(slots))
    rng.shuffle(slots)
    for sites in slots:
      amp, pair = one_amplicon(setup, seg, *sites, rng)
      contigs.append(Contig("a%05d" % (len(contigs) + 1), seg.name, amp,
                            pair, len(seg.seq)))
  return contigs


def write_contigs(path, contigs):
  with open(path, "w") as f:
    for c in contigs:
      f.write(">%s\n%s\n" % (c.name, c.amp.seq))


def write_truth(outdir, contigs):
  """amplicons.tsv.gz: amplicon, segment, kind, category, length and the
  origin of each base (labels: t primer tail, p primer bases which are
  the sequence of the segment, i primer bases which are not, T template);
  ends.tsv.gz: the ends of each amplicon (truth.py)."""
  with gzip.open(os.path.join(outdir, "amplicons.tsv.gz"), "wt") as out, \
       gzip.open(os.path.join(outdir, "ends.tsv.gz"), "wt") as ends:
    out.write("amplicon\tsegment\tkind\tcategory\tlength\tlabels\n")
    ends.write("\t".join(truth.ENDS_COLUMNS) + "\n")
    for c in contigs:
      out.write("%s\t%s\t%s\t%s\t%d\t%s\n"
                % (c.name, c.segment, c.amp.kind, c.amp.category,
                   len(c.amp.seq), c.amp.labels))
      ends.write(truth.ends_text(c.name, c.amp.ends, c.pair, c.length))
