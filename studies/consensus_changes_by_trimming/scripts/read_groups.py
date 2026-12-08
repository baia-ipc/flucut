"""Reads of the untrimmed run by where they start, and the base they carry.

For each position of a table with the columns run, record, position and
optionally segment (results/consensus_differences.tsv, the positions at
which trimming changes the consensus, substitutions and deletions; or
results/pileup_changes.tsv), the primary alignments of the untrimmed
reads (untrimmed.bam, mapped to the isolate's records) that cover the
position are split by the left end of their alignment L on the plus
strand of the record. The Uni12 end of an amplicon is its left end on
the plus strand, whatever the strand of the read: it is the start of the
read for plus-strand reads and the end of the read for minus-strand
reads. For each window W of the setting windows:

  start group    p - W <= L <= p   (the amplicon starts within W bases
                                    upstream of the position, or at it)
  through group  L < p - W         (the read runs through the position)

and each group is counted by the base the read carries at the position
(A, C, G, T, or - when the alignment has a deletion there). Written to
standard output: one row per run, position, window and strand set
(plus: plus-strand reads, whose start is the Uni12 end; minus; both),
and with --offsets one row per offset L - p (from minus the setting
offsets to 0) and strand.

Usage: python3 read_groups.py [--offsets] results/consensus_differences.tsv
"""

import collections
import csv
import multiprocessing
import os
import sys

import pysam

import trimmed_runs as tr

BASES = "ACGT-"


def reads_at(bam, ref, p):
  """(left end 1-based, strand, base) of the primary alignments over p
  (base: '-' for a deletion; reads whose alignment skips p are left out)."""
  out = []
  for column in bam.pileup(ref, p - 1, p, truncate=True, stepper="nofilter",
                           max_depth=10_000_000, min_base_quality=0,
                           ignore_overlaps=False, ignore_orphans=False):
    for entry in column.pileups:
      read = entry.alignment
      if read.is_secondary or read.is_supplementary or read.is_unmapped \
          or entry.is_refskip:
        continue
      base = "-" if entry.is_del else \
          read.query_sequence[entry.query_position].upper()
      out.append((read.reference_start + 1, "minus" if read.is_reverse
                  else "plus", base))
  return out


def strand_sets(reads):
  return {"plus": [r for r in reads if r[1] == "plus"],
          "minus": [r for r in reads if r[1] == "minus"],
          "both": reads}


def count(reads):
  c = collections.Counter(b for _, _, b in reads)
  return [c[b] for b in BASES]


def window_rows(meta, reads):
  for w in tr.setting("windows"):
    for name, rs in strand_sets(reads).items():
      start = [r for r in rs if meta["p"] - w <= r[0] <= meta["p"]]
      through = [r for r in rs if r[0] < meta["p"] - w]
      n1, n2 = len(start), len(through)
      share = round(n1 / (n1 + n2), 4) if n1 + n2 else "NA"
      yield (meta["run"], meta["segment"], meta["record"], meta["p"], w,
             name, n1, n2, share, *count(start), *count(through))


def offset_rows(meta, reads):
  for name, rs in strand_sets(reads).items():
    if name == "both":
      continue
    for o in range(-tr.setting("offsets"), 1):
      at = [r for r in rs if r[0] - meta["p"] == o]
      yield (meta["run"], meta["segment"], meta["record"], meta["p"], o,
             name, len(at), *count(at))


def position_rows(args):
  """The rows of one position (args: the table row, whether offsets)."""
  row, offsets = args
  meta = {"run": row["run"], "segment": row.get("segment", "NA"),
          "record": row["record"], "p": int(row["position"])}
  bam = pysam.AlignmentFile(
      tr.run_file(meta["run"], tr.UNTRIMMED, "bam"), "rb")
  reads = reads_at(bam, meta["record"], meta["p"])
  rows = offset_rows(meta, reads) if offsets else window_rows(meta, reads)
  return ["\t".join(map(str, r)) for r in rows]


def main():
  offsets = "--offsets" in sys.argv
  table = [a for a in sys.argv[1:] if a != "--offsets"][0]
  head = ["run", "segment", "record", "position"]
  base_cols = lambda g: [f"{g}_{b}" for b in "ACGTD"]
  if offsets:
    head += ["offset", "strand", "reads"] + base_cols("n")
  else:
    head += ["window", "strands", "n_start", "n_through", "share_start"]
    head += base_cols("start") + base_cols("through")
  print("\t".join(head))
  positions = [(row, offsets)
               for row in csv.DictReader(open(table), delimiter="\t")
               if row.get("type") != "ins"]
  # the positions in parallel (environment variable JOBS), written in order
  with multiprocessing.Pool(int(os.environ.get("JOBS", "1"))) as pool:
    for rows in pool.imap(position_rows, positions, chunksize=4):
      for row in rows:
        print(row)


if __name__ == "__main__":
  sys.exit(main())
