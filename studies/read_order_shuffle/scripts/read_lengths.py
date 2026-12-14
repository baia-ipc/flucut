#!/usr/bin/env python3
"""The length of the reads of each sample: all reads, and the first ones.

Usage:
    read_lengths.py <samples.tsv> <first reads> <jobs>

samples.tsv: sample and reads_1 (tab-separated, no header). Writes to the
standard output, one row per sample: the number of reads, and the mean,
median, 10th and 90th percentile of the read length over all reads and
over the first <first reads>.
"""

import multiprocessing
import statistics
import sys

from shuffle_reads import open_text

COLUMNS = ["sample", "reads", "mean_all", "median_all", "p10_all", "p90_all",
           "first_reads", "mean_first", "median_first", "p10_first",
           "p90_first"]


def lengths(path: str) -> list[int]:
  out = []
  with open_text(path) as f:
    for i, line in enumerate(f):
      if i % 4 == 1:
        out.append(len(line.rstrip("\n")))
  return out


def percentile(values: list[int], q: float) -> float:
  ordered = sorted(values)
  return ordered[min(len(ordered) - 1, int(q * len(ordered)))]


def summary(values: list[int]) -> list[float]:
  if not values:
    return [0, 0, 0, 0]
  return [round(statistics.fmean(values), 1), statistics.median(values),
          percentile(values, 0.1), percentile(values, 0.9)]


def one(args: tuple[str, str, int]) -> list:
  sample, path, first = args
  values = lengths(path)
  head = values[:first]
  return [sample, len(values)] + summary(values) + [len(head)] + summary(head)


def main() -> None:
  if len(sys.argv) != 4:
    sys.exit(__doc__)
  samples, first, jobs = sys.argv[1], int(sys.argv[2]), int(sys.argv[3])
  with open(samples) as f:
    todo = [(r[0], r[1], first) for r in
            (line.rstrip("\n").split("\t") for line in f) if len(r) > 1]
  with multiprocessing.Pool(jobs) as pool:
    rows = pool.map(one, todo)
  print("\t".join(COLUMNS))
  for row in sorted(rows):
    print("\t".join(str(x) for x in row))


if __name__ == "__main__":
  main()
