#!/usr/bin/env python3
"""Write the reads of a FASTQ file in a random order, or its first reads.

Usage:
    shuffle_reads.py <reads.fastq[.gz]> <output.fastq.gz> <seed>
    shuffle_reads.py --first <n> <reads.fastq[.gz]> <output.fastq.gz>

The same seed gives the same order. Every read is written once, whole.
"""

import gzip
import itertools
import random
import sys


def open_text(path: str, mode: str = "rt"):
  if path.endswith(".gz"):
    return gzip.open(path, mode, compresslevel=1) if "w" in mode \
        else gzip.open(path, mode)
  return open(path, mode)


def records(handle):
  """The reads of a FASTQ file as 4-line strings."""
  while True:
    lines = list(itertools.islice(handle, 4))
    if not lines:
      return
    if len(lines) < 4 or not lines[0].startswith("@"):
      raise ValueError("not a FASTQ file with four lines to a read")
    yield "".join(lines if lines[3].endswith("\n") else lines[:3] +
                  [lines[3] + "\n"])


def shuffled(reads: list[str], seed: int) -> list[str]:
  order = list(reads)
  random.Random(seed).shuffle(order)
  return order


def main() -> None:
  args = sys.argv[1:]
  if len(args) == 4 and args[0] == "--first":
    n, src, dst = int(args[1]), args[2], args[3]
    with open_text(src) as f:
      chosen = list(itertools.islice(records(f), n))
  elif len(args) == 3:
    src, dst, seed = args[0], args[1], int(args[2])
    with open_text(src) as f:
      chosen = shuffled(list(records(f)), seed)
  else:
    sys.exit(__doc__)
  with open_text(dst, "wt") as out:
    out.writelines(chosen)


if __name__ == "__main__":
  main()
