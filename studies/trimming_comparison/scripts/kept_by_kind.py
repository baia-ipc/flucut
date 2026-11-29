"""The primer bases which are not the template, by kind of read.

score_reads.py counts, over a whole sample, the primer bases kept which
are not the sequence of the segment at that position (label i of the
truth: the primer bases of an internally primed read, and those of a
primer of other segments, simulate.py --wrong-pair-share). This script
says which reads they come from: for each kind of read of the truth
(full, internal, wrong_pair, broken, ...), the reads, those which carry
such bases, the bases in the reads and the bases still there after the
trimming.

Usage:
  python3 kept_by_kind.py <simulation dir> <trimmed reads> <sample> <arm>
      [--no-header]
  python3 kept_by_kind.py --columns

Output: one row per kind of read (standard output), sorted by kind;
--columns prints the header only.
"""

import gzip
import sys

from studylib.pieces import base_name, read_fastq

COLUMNS = ["sample", "arm", "kind", "reads", "reads_with_primer_not_template",
           "primer_not_template_in", "primer_not_template_kept"]
COMPLEMENT = str.maketrans("ACGTN", "TGCAN")


def revcomp(seq):
  return seq.translate(COMPLEMENT)[::-1]


def read_truth(path):
  """the kind and the base labels of each simulated read"""
  truth = {}
  with gzip.open(path, "rt") as f:
    f.readline()
    for line in f:
      fields = line.rstrip("\n").split("\t")
      truth[fields[0]] = (fields[2], fields[4])
  return truth


def kept_parts(inputs, written):
  """for each input read, the (start, end) of its written pieces; a
  piece is located on either strand, and left out if it is in neither"""
  parts = {}
  for name, seq in written:
    if name not in inputs:
      name = base_name(name)
      if name not in inputs:
        sys.exit(f"{name}: read not in the simulation")
    read = inputs[name]
    start = read.find(seq)
    if start < 0:
      start = read.find(revcomp(seq))
    if start >= 0:
      parts.setdefault(name, []).append((start, start + len(seq)))
  return parts


def by_kind(truth, parts):
  """the counts of each kind of read, sorted by kind"""
  kinds = {}
  for name, (kind, labels) in truth.items():
    row = kinds.setdefault(kind, [0, 0, 0, 0])
    in_read = labels.count("i")
    row[0] += 1
    row[1] += in_read > 0
    row[2] += in_read
    for start, end in parts.get(name, []):
      row[3] += labels[start:end].count("i")
  return sorted(kinds.items())


def main():
  if sys.argv[1:] == ["--columns"]:
    print("\t".join(COLUMNS))
    return
  args = [a for a in sys.argv[1:] if a != "--no-header"]
  if len(args) != 4:
    sys.exit(__doc__)
  simdir, trimmed, sample, arm = args
  truth = read_truth(simdir + "/truth.tsv.gz")
  inputs = dict(read_fastq(simdir + "/reads.fastq.gz"))
  parts = kept_parts(inputs, read_fastq(trimmed))
  if "--no-header" not in sys.argv:
    print("\t".join(COLUMNS))
  for kind, counts in by_kind(truth, parts):
    print("\t".join([sample, arm, kind] + [str(c) for c in counts]))


if __name__ == "__main__":
  main()
