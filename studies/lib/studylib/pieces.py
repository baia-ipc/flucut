"""The pieces flucut writes, located in the reads they come from.

flucut cuts reads, it does not change their bases: every written read is
a piece of its input read, named after it (<read>, <read>_<part> for a
part of a split read, <read>_j<flank> for a flank cut at a junction).
"""

import re

from studylib.sequences import fastq_pairs, read_name


def read_fastq(path):
  """(name, sequence) of each record"""
  for title, seq in fastq_pairs(path):
    yield read_name(title), seq


def base_name(name):
  """the name of the input read of a written piece"""
  return re.sub(r"(_\d+)?(_j\d+)?$", "", name)


def kept_sets(path):
  """for each input read name, the sequences of the pieces written"""
  pieces = {}
  for name, seq in read_fastq(path):
    pieces.setdefault(base_name(name), []).append(seq)
  return pieces


def kept_positions(read, pieces):
  """the positions of <read> kept in <pieces> (a set); None if a piece
  is not in the read"""
  kept = set()
  for p in pieces:
    start = read.find(p)
    if start < 0:
      return None
    kept.update(range(start, start + len(p)))
  return kept
