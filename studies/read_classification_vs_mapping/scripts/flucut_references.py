#!/usr/bin/env python3
"""
The references flucut located the probes in, with the bases of the
conserved termini each record carries at its start and at its end.

flucut and the mapping both measure the distance of an end from the
first (or last) template base of its reference, after the conserved
terminus the record carries (none in a record which begins after it).
flucut writes the position of the probe in the record; the distance is
that position less these bases. The termini are found as both find them
(eval-tools/amplicon-classifier, references.py).

<classifier> is the folder of amplicon-classifier in the repository.

Usage:
    flucut_references.py <classifier> <output.tsv> <references.fasta>...
"""

import sys


def main(classifier: str, out: str, paths: list[str]) -> None:
  sys.path.insert(0, classifier)
  from amplicon_classifier.references import load_references
  rows = []
  for path in sorted(set(paths)):
    for r in load_references(path):
      rows.append((path, r.name, r.gene, r.length, r.t12, r.t13))
  with open(out, "w") as handle:
    handle.write("fasta\treference\tsegment\tlength\tterminus_12_bases"
                 "\tterminus_13_bases\n")
    for row in sorted(rows):
      handle.write("\t".join(map(str, row)) + "\n")
  print(f"{len(rows)} references written to {out}")


if __name__ == "__main__":
  if len(sys.argv) < 4:
    sys.exit(__doc__)
  main(sys.argv[1], sys.argv[2], sys.argv[3:])
