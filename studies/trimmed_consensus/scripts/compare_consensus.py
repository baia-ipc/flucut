"""Compare the IRMA consensus sequences of a run between its sets of
reads: trimmed against raw (what trimming changes), and deletion-free
against trimmed (what leaving out the pairs with a deletion read
changes).

The two sequences of a segment are aligned end to end (edlib, global).
Bases present in one sequence only at either end are counted as end
bases; every other difference is listed. A listed position is placed in
the longest open reading frame (ATG to stop) of the first sequence,
which is that of the main protein of the segment, and the codon and
residue of both sequences are given when it is a substitution.

Usage: python compare_consensus.py <consensus dir> <out dir> <sample>...
Input: <consensus dir>/<sample>/<set>/<segment>.fasta (sets raw, trimmed,
no_deletions).
Output, in <out dir>: consensus_segments.tsv (one row per sample, pair of
sets and segment), consensus_differences.tsv (one row per difference);
the column run names the sample.
"""
import csv
import glob
import os
import sys

import edlib

from studylib.orf import longest_orf, translate

PAIRS = [("raw", "trimmed"), ("trimmed", "no_deletions")]


def read_fasta(path):
  return "".join(line.strip() for line in open(path)
                 if not line.startswith(">")).upper()


def columns(a, b):
  """The alignment of b (query) to a (target) as pairs of bases, '-'
    for a gap."""
  r = edlib.align(b, a, mode="NW", task="path")
  nice = edlib.getNiceAlignment(r, b, a)
  return list(zip(nice["target_aligned"], nice["query_aligned"]))


def compare(a, b):
  """End bases and differences of b against a (positions on a,
    1-based)."""
  cols = columns(a, b)
  first = next(i for i, (x, y) in enumerate(cols) if x != "-" and y != "-")
  last = max(i for i, (x, y) in enumerate(cols) if x != "-" and y != "-")
  ends = {"start_only_first": 0, "start_only_second": 0,
      "end_only_first": 0, "end_only_second": 0}
  for side, rng in (("start", range(0, first)),
           ("end", range(last + 1, len(cols)))):
    for i in rng:
      x, y = cols[i]
      ends["%s_only_%s" % (side, "first" if y == "-" else "second")] += 1
  diffs, pos = [], sum(1 for x, _ in cols[:first] if x != "-")
  for x, y in cols[first:last + 1]:
    if x != "-":
      pos += 1
    if x != y:
      kind = "substitution" if "-" not in (x, y) else \
        ("deletion" if y == "-" else "insertion")
      diffs.append((pos, x, y, kind))
  return ends, diffs


def main(consensus_dir, out_dir, runs):
  seg_f = open(os.path.join(out_dir, "consensus_segments.tsv"), "w")
  dif_f = open(os.path.join(out_dir, "consensus_differences.tsv"), "w")
  seg_w = csv.writer(seg_f, delimiter="\t", lineterminator="\n")
  dif_w = csv.writer(dif_f, delimiter="\t", lineterminator="\n")
  seg_w.writerow(["run", "first", "second", "segment", "length_first",
          "length_second", "start_only_first",
          "start_only_second", "end_only_first",
          "end_only_second", "differences"])
  dif_w.writerow(["run", "first", "second", "segment", "position",
          "base_first", "base_second", "kind", "orf",
          "codon_number", "codon_first", "codon_second",
          "residue_first", "residue_second"])
  for run in runs:
    for first, second in PAIRS:
      files = sorted(glob.glob(os.path.join(consensus_dir, run, first,
                         "*.fasta")))
      for f in files:
        segment = os.path.basename(f)[:-6]
        g = os.path.join(consensus_dir, run, second,
                os.path.basename(f))
        a = read_fasta(f)
        if not os.path.exists(g):
          seg_w.writerow([run, first, second, segment, len(a)] +
                 ["NA"] * 6)
          continue
        b = read_fasta(g)
        ends, diffs = compare(a, b)
        seg_w.writerow([run, first, second, segment, len(a), len(b),
                ends["start_only_first"],
                ends["start_only_second"],
                ends["end_only_first"],
                ends["end_only_second"], len(diffs)])
        orf = longest_orf(a)
        for pos, x, y, kind in diffs:
          row = [run, first, second, segment, pos, x, y, kind]
          i = pos - 1
          if orf[0] <= i < orf[1]:
            n = (i - orf[0]) // 3
            c1 = a[orf[0] + 3 * n:orf[0] + 3 * n + 3]
            if kind == "substitution":
              c2 = c1[:(i - orf[0]) % 3] + y + \
                c1[(i - orf[0]) % 3 + 1:]
              row += ["%d-%d" % (orf[0] + 1, orf[1]), n + 1,
                  c1, c2, translate(c1), translate(c2)]
            else:
              row += ["%d-%d" % (orf[0] + 1, orf[1]), n + 1,
                  c1, "NA", translate(c1), "frameshift"]
          else:
            row += ["outside"] + ["NA"] * 5
          dif_w.writerow(row)
  seg_f.close()
  dif_f.close()


if __name__ == "__main__":
  if len(sys.argv) < 4:
    sys.exit(__doc__)
  main(sys.argv[1], sys.argv[2], sys.argv[3:])
