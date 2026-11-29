#!/usr/bin/env python3
"""Check that the category files of flucut --by-category hold exactly the
reads of a single-file run: the same FASTQ records (title, sequence,
qualities), each as often, in any order.

Usage:
  check_trimming.py <single.fastq.gz> <category.fastq.gz>...
Prints "same: <n> reads" or "different: ..." on the standard output.
"""

import collections
import gzip
import hashlib
import sys


def records(path):
  """The digests of the records of a FASTQ file, with their count."""
  counts = collections.Counter()
  with gzip.open(path, "rb") as f:
    while True:
      rec = [f.readline() for _ in range(4)]
      if not rec[0]:
        break
      counts[hashlib.blake2b(b"".join(rec), digest_size=16).digest()] += 1
  return counts


def main():
  if len(sys.argv) < 3:
    sys.exit(__doc__)
  single = records(sys.argv[1])
  split = collections.Counter()
  sizes = []
  for path in sys.argv[2:]:
    c = records(path)
    sizes.append(f"{path.split('.')[-3]} {sum(c.values())}")
    split += c
  n = sum(single.values())
  if single == split:
    print(f"same: {n} reads ({', '.join(sizes)})")
  else:
    print(f"different: {n} reads in the single file, "
          f"{sum(split.values())} in the category files; "
          f"{sum((single - split).values())} only in the single file, "
          f"{sum((split - single).values())} only in the category files")


if __name__ == "__main__":
  main()
