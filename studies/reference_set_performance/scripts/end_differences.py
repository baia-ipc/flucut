#!/usr/bin/env python3
"""
The read ends two sets call differently, with the mapping's call.

Usage:
    end_differences.py <samples.tsv> <first-set> <other-set> <out.tsv.gz> <j>

samples.tsv (sample, classifier_dir, flucut_dir_<set>...): per sample, the
mapping tables and the folder of each set's run. Every part of a read that
the mapping and both runs delimit in the same way (the same number of
parts as the mapping finds pieces) has two ends; each is counted under its
side, the call of the first set, the call of the other and the call of the
mapping (end_scores.difference_rows() says, for the ends the two call
differently, which set the mapping agrees with).
"""

import csv
import gzip
import os
import sys
from collections import Counter
from multiprocessing import Pool

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)),
                                "..", "..", "read_classification_vs_mapping",
                                "scripts"))
from amplicon_classifier.table import read_table  # noqa: E402
from end_calls import CALL_WORDS, SIDE_NAMES, load_flucut  # noqa: E402
from predictions_eval.end_pairs import paired_ends  # noqa: E402

HEADER = ["end", "first", "other", "mapping", "ends"]


def reads_file(folder):
  names = sorted(f for f in os.listdir(folder) if f.endswith(".fastq.gz"))
  return os.path.join(folder, names[0])


def pair_calls(pairs):
  """{side: (flucut call, mapping call)} of the ends of a part."""
  return {SIDE_NAMES[p.side]: (CALL_WORDS[p.flucut_call],
                               CALL_WORDS[p.mapping_call]) for p in pairs}


def sample_counts(job):
  classifier_dir, first_dir, other_dir = job
  first, other = load_flucut(reads_file(first_dir)), \
      load_flucut(reads_file(other_dir))
  counts = Counter()
  for read in read_table(os.path.join(classifier_dir, "reads.tsv.gz")):
    a, b = first.get(read.name), other.get(read.name)
    if a is None or b is None or read.unmapped or \
            len(a) != len(read.layout) or len(b) != len(read.layout):
      continue
    for i, unit in enumerate(read.layout):
      if unit is None:        # a part facing an amplicon that does not map
        continue
      ends_a = pair_calls(paired_ends(a[i], unit))
      ends_b = pair_calls(paired_ends(b[i], unit))
      for side, (call_a, truth) in ends_a.items():
        if side in ends_b:
          counts[side, call_a, ends_b[side][0], truth] += 1
  return counts


def main(argv):
  if len(argv) != 5:
    sys.exit(__doc__)
  samples, first_set, other_set, out, threads = argv
  with open(samples) as handle:
    rows = list(csv.DictReader(handle, delimiter="\t"))
  jobs = [(r["classifier_dir"], r["flucut_dir_" + first_set],
           r["flucut_dir_" + other_set]) for r in rows]
  total = Counter()
  with Pool(int(threads)) as pool:
    for counts in pool.imap(sample_counts, jobs):
      total.update(counts)
  lines = sorted("\t".join(map(str, k)) + f"\t{n}\n"
                 for k, n in total.items())
  with gzip.open(out, "wt") as handle:
    handle.write("\t".join(HEADER) + "\n" + "".join(lines))


if __name__ == "__main__":
  main(sys.argv[1:])
