"""Reading the outputs of DIPScan: breakpoint tables and the final BAM."""

import os

import pandas as pd
import pysam

from Bio.Seq import reverse_complement
from studylib.sequences import fastq_pairs

# DIPScan keeps a skipped region (CIGAR N) of at least this length as a
# deletion junction (params.skiptodel of its main.nf)
MIN_DELETION = 150
# and STAR is run with an overhang of at least 8 bases on each side
MIN_OVERHANG = 8


def breakpoints(outdir: str, sample: str, which: str) -> pd.DataFrame:
  """The table of <which> ("all" or "selected") breakpoint pairs."""
  path = os.path.join(outdir, "04_breakpoints",
            f"{which}_breakpoint_pairs_{sample}.tsv")
  return pd.read_csv(path, sep="\t")


def mapped_reads(outdir: str, sample: str) -> dict[str, int]:
  """Reads mapped to each reference (samtools idxstats)."""
  path = os.path.join(outdir, "03_stats", f"{sample}_stats.tsv")
  table = pd.read_csv(path, sep="\t", header=None)
  return {r: n for r, n in zip(table[0], table[2]) if r != "*"}


def bam_path(outdir: str, sample: str) -> str:
  return os.path.join(outdir, "01_reads_mapping", f"mapping_{sample}.bam")


def junction_of(read: pysam.AlignedSegment) -> str | None:
  """The deletion junction of an alignment, "first-last" deleted base
    (1-based), if it has exactly one long skipped region (as counted by
    DIPScan), else None."""
  skips = [(op, n) for op, n in read.cigartuples if op == 3]
  if len(skips) != 1:
    return None
  pos = read.reference_start
  for op, n in read.cigartuples:
    if op == 3:
      return f"{pos + 1}-{pos + n}"
    if op in (0, 2, 7, 8):
      pos += n
  return None


def _mates_by_sequence(pending: dict, reads_1: str, reads_2: str) -> dict:
  """The mate (1 or 2) of alignments without a mate flag (those of
    STAR, which maps the clipped reads as single reads), found by
    comparing their sequence to the two input files."""
  mates = {}
  for mate, path in ((1, reads_1), (2, reads_2)):
    for title, seq in fastq_pairs(path):
      name = title.split()[0].removesuffix(f"/{mate}")
      for key in pending.get(name, ()):
        if key in (seq, reverse_complement(seq)):
          mates[(name, key)] = mate
  return mates


def read_states(outdir: str, sample: str, reads_1: str,
        reads_2: str) -> dict[tuple[str, int], tuple[str, str]]:
  """For each read (name, mate) of the final BAM: (reference,
    junction or "")."""
  found, pending = [], {}
  with pysam.AlignmentFile(bam_path(outdir, sample)) as bam:
    for read in bam:
      if read.is_unmapped:
        continue
      state = (read.reference_name, junction_of(read) or "")
      mate = 1 if read.is_read1 else 2 if read.is_read2 else 0
      seq = read.query_sequence
      if mate == 0:
        pending.setdefault(read.query_name, set()).add(seq)
      found.append((read.query_name, mate, seq, state))
  by_sequence = _mates_by_sequence(pending, reads_1, reads_2)
  states = {}
  for name, mate, seq, state in found:
    mate = mate or by_sequence.get((name, seq), 0)
    states[(name, mate)] = state
  return states


def reads_across(outdir: str, sample: str, reference: str,
        position: int) -> int:
  """Alignments which continue from <position> - 1 to <position>
    (1-based) with at least MIN_OVERHANG aligned bases on each side."""
  count = 0
  with pysam.AlignmentFile(bam_path(outdir, sample)) as bam:
    for read in bam.fetch(reference, position - 2, position):
      for start, end in read.get_blocks():
        if (start <= position - 1 - MIN_OVERHANG
            and end >= position - 1 + MIN_OVERHANG):
          count += 1
          break
  return count
