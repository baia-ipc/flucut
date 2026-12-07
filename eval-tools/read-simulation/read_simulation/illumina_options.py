# (c) 2026 Giorgio Gonnella
"""The command-line options of read-simulation simulate-illumina."""

import argparse

from .options import add_amplicon_options


def build_parser():
  parser = argparse.ArgumentParser(
      prog="read-simulation simulate-illumina",
      description="Simulate Illumina read pairs of the influenza "
                  "amplicons with ReSeq, with the origin of every pair "
                  "known.")
  parser.add_argument("genome", help="FASTA of the eight segments")
  parser.add_argument("outdir")
  parser.add_argument(
      "--profile", required=True,
      help="the ReSeq error profile (the .reseq file made by "
           "`reseq illuminaPE --statsOnly`, with its .reseq.ipf file "
           "beside it)")
  size = parser.add_mutually_exclusive_group()
  size.add_argument(
      "--pairs", type=int, default=20000,
      help="read pairs of the whole sample (default 20000)")
  size.add_argument(
      "--pairs-per-amplicon", type=int, default=0,
      help="read pairs times the number of amplicons, instead of --pairs "
           "(ReSeq spreads them over the amplicons by length, not "
           "equally)")
  parser.add_argument(
      "--amplicons-per-segment", type=int, default=25,
      help="different amplicons made of each segment: each draws its own "
           "primer bases, its ends and its break (default 25)")
  parser.add_argument(
      "--read-length", type=int, default=0,
      help="cut the reads to this length, e.g. 100 or 150 (default 0: "
           "the lengths of the profile)")
  parser.add_argument(
      "--reseq", default="reseq",
      help="the ReSeq program (default: reseq, from the PATH)")
  parser.add_argument(
      "--threads", type=int, default=1,
      help="threads of ReSeq (default 1: with more, the same seed gives "
           "different reads)")
  add_amplicon_options(parser, 0.0)
  return parser
