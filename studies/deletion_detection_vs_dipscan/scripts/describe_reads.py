#!/usr/bin/env python3
"""
Describe read files: number, lengths, and reads with a conserved terminus.

Usage:
    describe_reads.py [options] <reads.fastq>...

Arguments:
    <reads.fastq>  FASTQ files, optionally gzipped.

Options:
    -w --window <n>  A terminus "at the start" ends within this many
                     bases of the read start [default: 25].
    -h --help        Show this help message and exit.
    -V --version     Show the script version and exit.
    -v --verbose     Enable verbose logging.
    -q --quiet       Suppress log output.

Writes a TSV to the standard output, one line per file. The termini are
the 12 and 13 conserved bases of the segment ends (the Uni12 and Uni13
primers without tail) and their reverse complements, matched exactly.
"""

import os

from docopt import docopt
from loguru import logger

from cli import set_logger
from reads import describe


def describe_reads(paths: list[str], window: int) -> None:
  header = None
  for path in paths:
    logger.info(f"reading {path}")
    counts = describe(path, window)
    if header is None:
      header = list(counts)
      print("file", *header, sep="\t")
    print(os.path.basename(path), *(counts[k] for k in header), sep="\t")


if __name__ == "__main__":
  args = docopt(__doc__, version="describe_reads.py 1.0")
  set_logger(args["--verbose"], args["--quiet"])
  describe_reads(args["<reads.fastq>"], int(args["--window"]))
