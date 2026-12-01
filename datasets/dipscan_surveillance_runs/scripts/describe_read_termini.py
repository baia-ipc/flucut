#!/usr/bin/env python3
"""
Count the reads which carry a conserved influenza segment terminus, and
show what precedes it, to see which RT-PCR primers a library was made
with and whether the amplicons were fragmented.

Usage:
    describe_read_termini.py [options] <fastq>...

Arguments:
    <fastq>  Gzipped FASTQ files; the run and the mate are taken from the
             file name (<run>_1.fastq.gz, <run>_2.fastq.gz).

Options:
    -n --reads=<n>   Reads examined per file, from its start [default: 400000].
    -w --window=<n>  A terminus "at the start" of a read begins within
                     this many bases [default: 40].
    -h --help        Show this help message and exit.
    -V --version     Show the script version and exit.
    -v --verbose     Enable verbose logging.
    -q --quiet       Suppress log output.

One line per file and terminus goes to standard output. Termini, as
they are written at the 5' end of the two strands of an amplicon:
  A_Uni12  AGCAAAAGCAGG or AGCGAAAGCAGG   influenza A, 3' end of the vRNA
  A_Uni13  AGTAGAAACAAGG                  influenza A, 5' end of the vRNA
  B_Uni9   AGCAGAAGC                      influenza B, 3' end of the vRNA
  B_Uni10  AGTAGAAACA or AGTAGTAACA       influenza B, 5' end of the vRNA
B_Uni10 is contained in A_Uni13, so influenza A reads count for both.
Columns: reads with the terminus at the start of the read, their share,
the commonest offsets of the terminus and the commonest sequences in
front of it (the primer tail, with counts); then the reads which contain
the reverse complement anywhere, i.e. which run into the other end of
the amplicon. B_Uni9 is short: with its reverse complement anywhere it
also matches by chance, so only the columns "at start" are reliable.
"""
import gzip
import re
import sys
from collections import Counter
from itertools import islice
from pathlib import Path

from docopt import docopt
from loguru import logger

VERSION = "1.0"
TERMINI = {
    "A_Uni12": "AGC[AG]AAAGCAGG",
    "A_Uni13": "AGTAGAAACAAGG",
    "B_Uni9": "AGCAGAAGC",
    "B_Uni10": "AGTAG[AT]AACA",
}
COMPLEMENT = str.maketrans("ACGT[]", "TGCA][")


def set_logger(verbose: bool, quiet: bool) -> None:
    logger.remove()
    if quiet:
        logger.add(lambda msg: None, level="DEBUG")
    elif verbose:
        logger.add(lambda msg: sys.stderr.write(msg), level="INFO")
    else:
        logger.add(lambda msg: sys.stderr.write(msg), level="WARNING")


def reverse_complement(pattern: str) -> str:
    return pattern.translate(COMPLEMENT)[::-1]


def read_sequences(fastq: Path, limit: int) -> list[str]:
    with gzip.open(fastq, "rt") as handle:
        return [line.rstrip() for line in islice(handle, 1, 4 * limit, 4)]


def top(counter: Counter, n: int = 3) -> str:
    return ",".join(f"{key}:{count}" for key, count in counter.most_common(n))


def terminus_row(name: str, reads: list[str], window: int) -> list:
    forward = re.compile(TERMINI[name])
    reverse = re.compile(reverse_complement(TERMINI[name]))
    offsets: Counter = Counter()
    tails: Counter = Counter()
    n_reverse = 0
    for seq in reads:
        hit = forward.search(seq, 0, window + 14)
        if hit and hit.start() <= window:
            offsets[hit.start()] += 1
            tails[seq[:hit.start()] or "-"] += 1
        if reverse.search(seq):
            n_reverse += 1
    n_start = sum(offsets.values())
    return [name, n_start, f"{n_start / len(reads):.4f}", top(offsets),
            top(tails), n_reverse, f"{n_reverse / len(reads):.4f}"]


def describe_read_termini(fastqs: list[Path], limit: int, window: int) -> None:
    print("run", "mate", "reads_examined", "longest_read",
          "share_of_reads_at_longest", "terminus", "reads_terminus_at_start",
          "share_at_start", "commonest_offsets", "commonest_preceding",
          "reads_with_reverse_complement", "share_reverse_complement",
          sep="\t")
    for fastq in fastqs:
        run, mate = fastq.name.split(".")[0].rsplit("_", 1)
        reads = read_sequences(fastq, limit)
        lengths = Counter(len(seq) for seq in reads)
        longest = max(lengths)
        logger.info(f"{fastq}: {len(reads)} reads")
        for name in TERMINI:
            print(run, mate, len(reads), longest,
                  f"{lengths[longest] / len(reads):.3f}",
                  *terminus_row(name, reads, window), sep="\t")


if __name__ == "__main__":
    args = docopt(__doc__, version=VERSION)
    set_logger(args["--verbose"], args["--quiet"])
    describe_read_termini([Path(f) for f in args["<fastq>"]],
                          int(args["--reads"]), int(args["--window"]))
