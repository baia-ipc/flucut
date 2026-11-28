#!/usr/bin/env python3
"""
The references flucut located the probes in, with the bases of the
conserved termini each record carries at its start and at its end.

flucut measures the distance of a probe from the first (or last) base
of the record; a record which carries the 12 or 13 bases of the
conserved terminus puts a normal amplicon's probe 12 or 13 bases in.
To compare flucut's terminal window with that of the mapping, which
counts from the first template base after the terminus, the distances
are corrected by these numbers. The termini are found as flucut-posthoc
finds them in its own references.

Run with the Python of flucut-posthoc; <posthoc_dir> is the posthoc
folder of the build which produced the mapping summaries.

Usage:
    flucut_references.py <posthoc_dir> <output.tsv> <references.fasta>...
"""

import sys


def main(posthoc: str, out: str, paths: list[str]) -> None:
    sys.path.insert(0, posthoc)
    from flucut_posthoc.references import load_references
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
