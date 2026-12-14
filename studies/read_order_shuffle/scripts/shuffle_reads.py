#!/usr/bin/env python3
"""Write some reads of a sample in a random order, or in the order of the file.

Usage:
    shuffle_reads.py <reads> <output.fastq.gz> <seed> <n>
    shuffle_reads.py <reads> <output.fastq.gz> order <n>

<reads> is a FASTQ file (gzip or not) or a folder of them (the chunks
MinKNOW writes: read in the order of the number ending each file name).
With a seed, all the reads are put in the random order of that seed and
the first <n> are written; with "order", the first <n> reads of the
files as they are. The same seed gives the same order.
"""

import gzip
import itertools
import os
import random
import re
import sys


def open_text(path: str, mode: str = "rt"):
  if path.endswith(".gz"):
    return gzip.open(path, mode, compresslevel=1) if "w" in mode \
        else gzip.open(path, mode)
  return open(path, mode)


def natural(name: str) -> list:
  return [int(t) if t.isdigit() else t for t in re.split(r"(\d+)", name)]


def read_files(path: str) -> list[str]:
  """The file, or the files of a folder in the order they were written."""
  if not os.path.isdir(path):
    return [path]
  names = [n for n in os.listdir(path) if ".fastq" in n]
  return [os.path.join(path, n) for n in sorted(names, key=natural)]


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


def all_records(path: str):
  for name in read_files(path):
    with open_text(name) as f:
      yield from records(f)


def shuffled(reads: list[str], seed: int) -> list[str]:
  order = list(reads)
  random.Random(seed).shuffle(order)
  return order


def main() -> None:
  if len(sys.argv) != 5:
    sys.exit(__doc__)
  src, dst, how, n = sys.argv[1], sys.argv[2], sys.argv[3], int(sys.argv[4])
  if how == "order":
    chosen = list(itertools.islice(all_records(src), n))
  else:
    chosen = shuffled(list(all_records(src)), int(how))[:n]
  with open_text(dst, "wt") as out:
    out.writelines(chosen)


if __name__ == "__main__":
  main()
