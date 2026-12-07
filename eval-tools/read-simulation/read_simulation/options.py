# (c) 2026 Giorgio Gonnella
"""The command-line options of read-simulation simulate."""

import argparse

from .primers import PRIMERS, PRIMERS_A
from .sites import MAX_MISMATCHES, MIN_DISTANCE


def add_amplicon_options(parser, internal_share):
  """The options which decide how the amplicons of a genome are made
  (shared by simulate and simulate-illumina); <internal_share> is the
  default of --internal-share."""
  parser.add_argument(
      "--virus", default="a", choices=sorted(PRIMERS),
      help="the type of influenza the genome is, which chooses the "
           "primers of each segment (default: a)")
  parser.add_argument(
      "--scheme-a", default="uni12-mbt13", choices=sorted(PRIMERS_A),
      help="influenza A: the protocol of the primers, named as the "
           "scheme of flucut (default: uni12-mbt13)")
  parser.add_argument(
      "--internal-share", type=float, default=internal_share,
      help="share of the HA reads started at the position of HA most "
           "similar to the left primer (default %g)" % internal_share)
  parser.add_argument(
      "--internal-5p-share", type=float, default=0.0,
      help="share of all the reads started at an internal site of the "
           "left primer (Uni12), drawn among the sites of every segment "
           "(default 0: none)")
  parser.add_argument(
      "--internal-3p-share", type=float, default=0.0,
      help="share of all the reads ended at an internal site of the "
           "right primer (Uni13), drawn among the sites of every segment "
           "(default 0: none)")
  parser.add_argument(
      "--max-site-mismatches", type=int, default=MAX_MISMATCHES,
      help="mismatches allowed between a primer and an internal site "
           "(default %d)" % MAX_MISMATCHES)
  parser.add_argument(
      "--min-site-distance", type=int, default=MIN_DISTANCE,
      help="bases between an internal site and the terminus of its "
           "segment, at least (default %d)" % MIN_DISTANCE)
  parser.add_argument(
      "--right-tails", default="",
      help="the tail of the right primer of each amplicon, drawn from "
           "<tail>:<weight>,...: a sequence, none or scheme (the tail "
           "of the primer scheme), e.g. none:0.5,CGGGTTATT:0.5 "
           "(default: the tail of the scheme)")
  parser.add_argument(
      "--broken-share", type=float, default=0.05,
      help="share of the amplicons broken in the middle (default 0.05)")
  parser.add_argument(
      "--first-site", action="store_true",
      help="if several positions of HA are equally similar to the "
           "primer, use the first for --internal-share (default: stop, "
           "the site must be unique)")
  parser.add_argument(
      "--wrong-pair-share", type=float, default=0.0,
      help="share of the amplicons primed, at the terminus of their "
           "segment, by the primer pair of other segments (influenza B, "
           "whose primers are not the same in every segment): their "
           "primer bases are not the sequence of the segment there and "
           "must all be removed (default 0: none)")
  parser.add_argument("--seed", type=int, default=1)


def build_parser():
  parser = argparse.ArgumentParser(
      prog="read-simulation simulate",
      description="Simulate amplicon reads of influenza with a truth.")
  parser.add_argument("genome")
  parser.add_argument("outdir")
  add_amplicon_options(parser, 0.6)
  parser.add_argument("--reads-per-segment", type=int, default=400)
  parser.add_argument(
      "--error-rate", type=float, default=0.04,
      help="mean of the error rate drawn for each read (normal, standard "
           "deviation half the mean, between 0.005 and 0.15, or 3 times "
           "the mean if higher; default 0.04)")
  parser.add_argument(
      "--barcodes", type=int, default=0, choices=range(0, 5),
      help="native barcoding: each amplicon gets the adapter of one of the "
           "first N barcodes (NB01-NB04) at both ends (default 0: none)")
  parser.add_argument(
      "--segment-reads", default="",
      help="the reads of some segments, as <segment number>:<reads>, "
           "comma-separated (default: --reads-per-segment for all)")
  parser.add_argument(
      "--shuffle", action="store_true",
      help="write the reads in random order (default: by segment)")
  parser.add_argument(
      "--joined-share", type=float, default=0.0,
      help="share of the reads which are two amplicons joined end to end, "
           "the second one of any segment (default 0: none)")
  parser.add_argument(
      "--flank-max", type=int, default=40,
      help="the random flanking bases at each end of a read: 0 to this "
           "number (default 40; 0: the reads begin and end with their "
           "amplicon, or with its barcoding adapters)")
  parser.add_argument(
      "--read-prefix", default="",
      help="a prefix of the read names (default: none)")
  return parser
