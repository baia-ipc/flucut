# (c) 2026 Giorgio Gonnella
"""Simulate reads of the influenza multisegment RT-PCR, with a truth.

The reads are simulated from a complete genome (the eight segments with
their conserved termini; see README.md for the one
used), as amplicons of the default scheme of flucut for the type of the
genome (--virus).

For influenza A (the default) both primers are the same in every
segment: the degenerate untailed Uni12 primer (AGCRAAAGCAGG) at the
start of each segment and the tailed Uni13 primer (mbtuni-13) at its
end; --scheme-a gives the primers of another protocol (mbt, opti,
uni-inf or uni, as the schemes of flucut), which differ in the tails
in front of the same termini. For influenza B the primers are the
IBV-GA2 cocktail, whose six pairs each serve one or two segments, so
the pair of a segment is the one designed for it; each of its primers
is a 5' tail and then the bases of the segment at that end.

The bases under a primer come from the primer, not from the segment: in
particular the R of Uni12 is A or G at random in each read, whatever
the segment has.

Internal priming: a primer can anneal inside a segment, where its 3'
end matches the template (the last 6 bases with at most 1 mismatch, the
last 2 with none, all of it with at most --max-site-mismatches). Such
sites are looked for in every segment, for the left primer (Uni12 in
influenza A: a 5' site) and for the right primer (Uni13: a 3' site); a
site is drawn with weight 2^-mismatches (sites.py). A share
--internal-5p-share of all the reads starts at a 5' site and a share
--internal-3p-share ends at a 3' site (in the segment of the 5' site,
after it, if both), with the bases of the primer, which replace those of
the template; the site is drawn among those of every segment, and its
reads count in the reads of its segment. --internal-share starts, in
addition, that share of the HA reads (the record with "segment 4" in its
header; "segment 4" is the HA of both types) at the position of HA most
similar to the left primer (fewest mismatches, without gaps; found in
the sequence, not chosen, and written to site.tsv). --right-tails
draws the tail of the right primer of each amplicon, e.g.
none:0.5,CGGGTTATT:0.5 for half of the amplicons untailed and half with
that tail.

With --barcodes, each amplicon gets the native barcoding adapter of
Oxford Nanopore (flank, barcode, flank: sequences of Dorado) of one of
the first N barcodes at both ends, as in a ligation library. Each read
gets, independently: an orientation; random flanking bases, 0 to 40
at each end (--flank-max; standing for adapter and barcode remnants:
random, not a real adapter sequence); sometimes a start or an end
inside a primer, or a break in the middle; and sequencing errors
(substitutions, insertions and deletions) at a rate drawn for each read
(--error-rate: its mean).
With --joined-share, a share of the reads is two amplicons joined end to
end, as a ligation library also gives: the second one is of any segment,
each has its own orientation, and 0 to 20 other bases lie between them.
These are modelling choices, documented here and in
README.md, not measured properties of a run.

Outputs, in <outdir>:
  reads.fastq.gz   the reads
  truth.tsv.gz     for each read: name, segment, kind (full, internal,
                   dimer, broken, joined), orientation, the origin of each of
                   its bases (a string as long as the read: f flank,
                   including the barcoding adapters,
                   t primer tail, p primer bases at a terminus which
                   are the sequence of the segment there, i primer
                   bases which are not (at the internal priming site,
                   or of a primer of other segments, see
                   --wrong-pair-share), T template), the
                   barcode (or none), the number of amplicons in
                   the read (2 if joined) and its category (flucut's:
                   terminal_5p, internal_5p, internal_3p, fragment,
                   unplaced_fragment)
  ends.tsv.gz      for each end of each read (5p, 3p): origin (terminal,
                   internal, no primer), site, position, distance from
                   the terminus, mismatches, tail, primer bases kept
                   (see truth.py)
  sites.tsv        the internal priming sites of every segment
  genome.fasta     the truth (a copy of the input genome)
  barcodes.fasta   with --barcodes: the barcoding adapters used
                   (flank, barcode, flank), named NB01 to NB04
  site.tsv         with --internal-share: the site of HA (segment,
                   0-based start, template bases replaced, primer,
                   mismatches)

The reads are written segment after segment; --shuffle writes them in
random order, as a sequencer does (flucut chooses its references from
the first reads). --segment-reads gives some segments another number of
reads (e.g. 1:8,2:20: 8 reads of segment 1, 20 of segment 2), for
samples with uneven coverage. --first-site accepts an HA with several
positions equally similar to the primer. --read-prefix names the reads
<prefix>r00001, ..., so that the reads of several simulations can be
put together (read-simulation mix).

Usage:
  read-simulation simulate <genome.fasta> <outdir> \\
      [--reads-per-segment N] [--internal-5p-share X] \\
      [--internal-3p-share X] [--right-tails SPEC] [--seed S]
"""

import collections
import os
import random
import re

from Bio.Seq import reverse_complement

from . import truth
from .amplicon import add_errors, amplicon
from .fasta import read_fasta
from .options import build_parser
from .primers import PRIMERS, PRIMERS_A, pair_of, parse_right_tails
from .sites import MIN_BODY, Site, best_site, draw_site, sites_of_segment

# the native barcoding adapters of Oxford Nanopore (flank, barcode,
# flank), as defined in Dorado (utils/barcode_kits.cpp, commit e72f149,
# quoted in src/kits/kits.rs of Barbell 0.3.3): NB01 to NB04
NB_FRONT = "ATTGCTAAGGTTAA"
NB_REAR = "CAGCACCT"
NB_BARCODES = ["CACAAAGACACCGACAACTTTCTT", "ACAGACGACTACAAACGGAATCGA",
               "CCTGGTAACTGGGACACAAGACTC", "TAGGGAAACACGATAGAATCCGAA"]


class Segment:
  """A segment of the genome: name, sequence, number, the primers of
  its type of influenza and its internal priming sites (looked for only
  if an internal share asks for them)."""

  def __init__(self, name, seq, number, primers, args):
    self.name, self.seq, self.number = name, seq, number
    self.primers = primers
    pair = pair_of(primers, number)
    self.sites5, self.sites3 = [], []
    if args.internal_5p_share > 0 or args.internal_3p_share > 0:
      sites = sites_of_segment(
          name, seq, pair.left[len(pair.left_tail):],
          reverse_complement(pair.right)[len(pair.right_tail):],
          args.max_site_mismatches, args.min_site_distance)
      self.sites5 = [s for s in sites if s.end == "5p"]
      self.sites3 = [s for s in sites if s.end == "3p"]


def segment_numbers(genome, virus):
  """The segment number of each record, from its header; influenza A
  can be simulated from records which do not say (its primers are the
  same in every segment), influenza B cannot."""
  numbers = {}
  for name, _, header in genome:
    m = re.search(r"segment (\d)", header)
    if m:
      numbers[name] = int(m.group(1))
    elif virus != "a":
      raise SystemExit("the header of %s does not say which segment it "
                       "is, which the primers of influenza %s need"
                       % (name, virus.upper()))
    else:
      numbers[name] = 1
  return numbers


def choose_tail(tails, scheme_tail, rng):
  """The tail of the right primer of an amplicon (None: the scheme's)."""
  if tails is None:
    return None
  tail = rng.choices(tails[0], weights=tails[1])[0]
  return scheme_tail if tail == "scheme" else "" if tail == "none" else tail


def adapter_of(barcodes, rng):
  if barcodes == 0:
    return "none", ""
  b = rng.randrange(barcodes)
  return "NB%02d" % (b + 1), NB_FRONT + NB_BARCODES[b] + NB_REAR


# what a read depends on besides its segment: the options, all the
# segments, the tails of the right primer (parse_right_tails), the site of
# HA for --internal-share and the primer pair of other segments of each
# segment (--wrong-pair-share)
Setup = collections.namedtuple(
    "Setup", "args segments tails ha_site wrong_pairs")


def one_amplicon(setup, seg, site5, site3, rng):
  """An amplicon of a segment, primed at the given sites (None: at the
  terminus)."""
  args = setup.args
  scheme_tail = pair_of(seg.primers, seg.number).right_tail
  pair = pair_of(seg.primers, seg.number,
                 choose_tail(setup.tails, scheme_tail, rng))
  if site5 is None and site3 is None and setup.ha_site is not None and \
     seg.name == setup.ha_site.segment and rng.random() < args.internal_share:
    site5 = setup.ha_site
  amp = amplicon(seg.seq, pair, rng, site5, site3,
                 setup.wrong_pairs.get(seg.name), args.wrong_pair_share,
                 args.broken_share)
  return amp, pair


def plan_internal(segments, args, n_reads, rng):
  """The internal reads of the simulation, by segment name: (5' site,
  3' site) of each. Of the <n_reads> reads, a share --internal-5p-share
  starts at a 5' site and a share --internal-3p-share ends at a 3' site
  (after the 5' site if both are drawn); the sites of all the segments
  are candidates, so a segment has internal reads in proportion to its
  sites."""
  sites5 = [s for seg in segments for s in seg.sites5]
  sites3 = [s for seg in segments for s in seg.sites3]
  by_segment = {}
  for _ in range(n_reads):
    i5 = args.internal_5p_share > 0 and sites5 and \
        rng.random() < args.internal_5p_share
    i3 = args.internal_3p_share > 0 and sites3 and \
        rng.random() < args.internal_3p_share
    site5 = draw_site(sites5, rng) if i5 else None
    site3 = None
    if i3:
      own = [s for s in sites3 if site5 is None or s.segment == site5.segment]
      after = site5.start + site5.length + MIN_BODY if site5 else None
      site3 = draw_site(own, rng, after)
    if site5 or site3:
      name = (site5 or site3).segment
      by_segment.setdefault(name, []).append((site5, site3))
  return by_segment


def make_read(setup, n, seg, sites, rng):
  """The FASTQ record, truth line and ends lines of a read of a segment
  primed at <sites> (5' site, 3' site)."""
  args = setup.args
  amp, pair = one_amplicon(setup, seg, *sites, rng)
  seq, labels, kind = amp.seq, amp.labels, amp.kind
  n_amplicons = 1
  if args.joined_share > 0 and rng.random() < args.joined_share:
    # a second amplicon, of any segment, joined to the first one: each
    # in its own orientation, 0 to 20 other bases between them
    other = rng.choice(setup.segments)
    amp2, _ = one_amplicon(setup._replace(ha_site=None), other, None, None,
                           rng)
    seq2, labels2 = amp2.seq, amp2.labels
    if rng.random() < 0.5:
      seq, labels = reverse_complement(seq), labels[::-1]
    if rng.random() < 0.5:
      seq2, labels2 = reverse_complement(seq2), labels2[::-1]
    gap = rng.randint(0, 20)
    seq += "".join(rng.choice("ACGT") for _ in range(gap)) + seq2
    labels += "f" * gap + labels2
    kind = "joined"
    n_amplicons = 2
  barcode, adapter = adapter_of(args.barcodes, rng)
  if adapter:
    seq = adapter + seq + reverse_complement(adapter)
    labels = "f" * len(adapter) + labels + "f" * len(adapter)
  strand = "+"
  if rng.random() < 0.5:
    seq, labels = reverse_complement(seq), labels[::-1]
    strand = "-"
  lf = rng.randint(0, args.flank_max)
  rf = rng.randint(0, args.flank_max)
  seq = ("".join(rng.choice("ACGT") for _ in range(lf)) + seq +
         "".join(rng.choice("ACGT") for _ in range(rf)))
  labels = "f" * lf + labels + "f" * rf
  rate = min(max(rng.gauss(args.error_rate, args.error_rate / 2), 0.005),
             max(0.15, 3 * args.error_rate))
  read, read_labels = add_errors(seq, labels, rate, rng)
  qual = "".join(chr(33 + rng.randint(8, 30)) for _ in read)
  name = "%sr%05d" % (args.read_prefix, n)
  return ("@%s\n%s\n+\n%s\n" % (name, read, qual),
          "%s\t%s\t%s\t%s\t%s\t%s\t%d\t%s\n"
          % (name, seg.name, kind, strand, read_labels, barcode,
             n_amplicons, amp.category),
          truth.ends_text(name, amp.ends, pair, len(seg.seq)))


def write_sites(outdir, segments):
  with open(os.path.join(outdir, "sites.tsv"), "w") as f:
    f.write("end\tsegment\tstart\tmismatches\tdistance\ttemplate\n")
    for seg in segments:
      for s in seg.sites5 + seg.sites3:
        f.write("%s\t%s\t%d\t%d\t%d\t%s\n"
                % (s.end, s.segment, s.start, s.mismatches, s.distance,
                   seg.seq[s.start:s.start + s.length]))


def ha_internal_site(args, segments, primers):
  """The position of HA most similar to the left primer, for
  --internal-share, written to site.tsv; None if the share is 0."""
  ha = [s for s in segments if s.number == 4]
  if len(ha) != 1:
    raise SystemExit("one HA record (\"segment 4\" in its header) is "
                     "needed in the genome")
  left, tail = primers[4][0]
  primer = left[tail:]
  dist, start = best_site(primer, ha[0].seq, 50, args.first_site)
  with open(os.path.join(args.outdir, "site.tsv"), "w") as f:
    f.write("segment\tstart\treplaced\tprimer\tmismatches\n")
    f.write("%s\t%d\t%s\t%s\t%d\n"
            % (ha[0].name, start, ha[0].seq[start:start + len(primer)],
               primer, dist))
  return Site("5p", ha[0].name, start, dist, start, len(primer))


def build_setup(args, genome):
  """The segments of a genome and the Setup the amplicons are made
  from: the primers of its type, the tails of the right primer, the
  site of HA (written to site.tsv in args.outdir) and the pair of other
  segments used by --wrong-pair-share."""
  numbers = segment_numbers(genome, args.virus)
  primers = PRIMERS[args.virus]
  if args.virus == "a":
    primers = {n: PRIMERS_A[args.scheme_a] for n in range(1, 9)}
  missing = [n for n in sorted(set(numbers.values())) if n not in primers]
  if missing:
    raise SystemExit("no primers of influenza %s for segment %s"
                     % (args.virus.upper(), missing[0]))
  segments = [Segment(name, seq, numbers[name], primers, args)
              for name, seq, _ in genome]
  ha_site = ha_internal_site(args, segments, primers) \
      if args.internal_share > 0 else None
  # for --wrong-pair-share: for each segment, the pair of a segment
  # whose primers differ from its own (none where every pair is the
  # same, as in influenza A)
  pairs = {s.name: pair_of(primers, s.number) for s in segments}
  wrong_pairs = {}
  for s in segments:
    other = next((p for p in pairs.values()
                  if p.left != pairs[s.name].left), None)
    if other is not None:
      wrong_pairs[s.name] = other
  setup = Setup(args, segments, parse_right_tails(args.right_tails),
                ha_site, wrong_pairs)
  return segments, setup


def main(argv=None):
  args = build_parser().parse_args(argv)
  rng = random.Random(args.seed)
  segment_reads = {}
  for item in filter(None, args.segment_reads.split(",")):
    number, _, reads = item.partition(":")
    segment_reads[int(number)] = int(reads)
  genome = read_fasta(args.genome)
  os.makedirs(args.outdir, exist_ok=True)
  segments, setup = build_setup(args, genome)
  write_sites(args.outdir, segments)
  with open(os.path.join(args.outdir, "genome.fasta"), "w") as f:
    for _, seq, header in genome:
      f.write(">%s\n%s\n" % (header, seq))
  if args.barcodes > 0:
    with open(os.path.join(args.outdir, "barcodes.fasta"), "w") as f:
      for b in range(args.barcodes):
        f.write(">NB%02d\n%s\n" % (b + 1,
                                    NB_FRONT + NB_BARCODES[b] + NB_REAR))
  quota = {s.name: segment_reads.get(s.number, args.reads_per_segment)
           for s in segments}
  planned = plan_internal(segments, args, sum(quota.values()), rng)
  records, n = [], 0
  for seg in segments:
    # the internal reads count in the reads of their segment
    slots = planned.get(seg.name, [])
    slots = slots + [(None, None)] * max(0, quota[seg.name] - len(slots))
    rng.shuffle(slots)
    for sites in slots:
      n += 1
      records.append(make_read(setup, n, seg, sites, rng))
  if args.shuffle:
    # (a generator of its own: the reads are the same with and without)
    random.Random(args.seed).shuffle(records)
  truth.write_tables(args.outdir, records)


if __name__ == "__main__":
  main()
