"""Positions where trimming changes the bases of the reads, whole genome.

The primary alignments of the untrimmed reads and of the reads trimmed
by flucut (the arm given the isolate's records, else the trimmed arm of
the settings; both mapped to the records) are piled up; at each position
the share of each base (A, C, G, T; deletions are not counted) is computed.
A position is written when both piles have at least pileup_min_depth reads
and the share of some base differs by at least pileup_min_shift between
them (settings). Columns: the bases with the largest share in each
pile and the largest shift. majority_changes is yes when these bases differ.

Usage: python3 pileup_changes.py > results/pileup_changes.tsv
"""

import multiprocessing
import os
import sys

import pysam

import trimmed_runs as tr


def primary(read):
  return not (read.is_secondary or read.is_supplementary
              or read.is_unmapped)


def shares(bam, ref):
  """{position (1-based): (depth, {base: share})} for a reference, from
  the bases A, C, G, T of the primary alignments."""
  cov = bam.count_coverage(ref, quality_threshold=0, read_callback=primary)
  out = {}
  for i in range(len(cov[0])):
    n = sum(c[i] for c in cov)
    if n:
      out[i + 1] = (n, {b: cov[k][i] / n for k, b in enumerate("ACGT")
                        if cov[k][i]})
  return out


def run_rows(run):
  """The rows of the positions of one run."""
  min_depth = tr.setting("pileup_min_depth")
  min_shift = tr.setting("pileup_min_shift")
  rows = []
  u = pysam.AlignmentFile(tr.run_file(run, tr.UNTRIMMED, "bam"))
  t = pysam.AlignmentFile(tr.run_file(run, tr.bam_arm(), "bam"))
  for ref in u.references:
    su, st = shares(u, ref), shares(t, ref)
    for pos in sorted(su):
      if pos not in st or su[pos][0] < min_depth or st[pos][0] < min_depth:
        continue
      bases = set(su[pos][1]) | set(st[pos][1])
      shift = max(abs(su[pos][1].get(b, 0) - st[pos][1].get(b, 0))
                  for b in bases)
      if shift < min_shift:
        continue
      tu = max(su[pos][1], key=su[pos][1].get)
      tt = max(st[pos][1], key=st[pos][1].get)
      rows.append("\t".join(map(str, [
          run, ref, pos, su[pos][0], st[pos][0], tu, tt,
          round(su[pos][1][tu], 3), round(st[pos][1][tt], 3),
          round(shift, 3), "yes" if tu != tt else "no"])))
  return rows


def main():
  print("\t".join(["run", "record", "position", "depth_untrimmed",
                   "depth_trimmed", "top_untrimmed", "top_trimmed",
                   "share_top_untrimmed", "share_top_trimmed",
                   "largest_shift", "majority_changes"]))
  # the runs in parallel (environment variable JOBS), written in order
  with multiprocessing.Pool(int(os.environ.get("JOBS", "1"))) as pool:
    for rows in pool.imap(run_rows, tr.runs()):
      for row in rows:
        print(row)


if __name__ == "__main__":
  sys.exit(main())
