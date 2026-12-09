#!/usr/bin/env python3
# (c) 2026 Giorgio Gonnella
"""The residue of each of some sites in the consensus before and after the
default run, for each sample, and whether the fixing of internal priming
makes the change.

  site_outcomes.py --attributed <attributed_changes.tsv> --samples
      <samples.tsv> --sites <gene:residue> ... --out <file>

<samples.tsv> has the samples in its first column (as run.sh writes
groups.tsv); a site is the gene and the residue number in its protein
(HA:351). Writes <file>: a row for each sample and site with raw_residue
and default_residue (the residue of the consensus before and after; the
one-letter codes of the tables, a mixture is a pair joined by a slash, X is
a codon with an N) and outcome:

  fixed                the change is made by the fixing of internal
                       priming (the arm that only removes the internal
                       primers makes it too) and the residue changes
  same residue         the same, and the residue is the same
  no call              the change is made by the fixing of internal
                       priming and the codon has an N after
  not internal priming the default run changes the site and the arm
                       makes none of its changes there
  unchanged            the default run does not change the site

The tables list a change only where at least 50 reads agree with the call
on each side (consensus_pairs.py, class low_depth), so a site with fewer
reads is `unchanged` here whatever the consensus says; the codon at one
site is read from the consensus itself by the evaluation
priming_site_codon.
"""

import argparse
import csv
import os
import sys

from attribute_changes import write

CAUSED = ("internal priming", "both")


def residues(rows, column):
  found = {r[column] for r in rows}
  return "X" if "X" in found else "/".join(sorted(found))


def outcome(rows):
  if not rows:
    return "unchanged"
  if not any(r["attribution"] in CAUSED for r in rows):
    return "not internal priming"
  after = residues(rows, "aa_after")
  if "X" in after:
    return "no call"
  return "same residue" if after == residues(rows, "aa_before") else "fixed"


def main():
  ap = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
  ap.add_argument("--attributed", required=True)
  ap.add_argument("--samples", required=True)
  ap.add_argument("--sites", nargs="+", required=True)
  ap.add_argument("--out", required=True)
  args = ap.parse_args()
  by_site = {}
  with open(args.attributed, newline="") as handle:
    for r in csv.DictReader(handle, delimiter="\t"):
      if r["kind"] != "indel":
        by_site.setdefault((r["sample_id"], r["gene"], r["residue"]),
                           []).append(r)
  with open(args.samples, newline="") as handle:
    samples = [r[0] for r in csv.reader(handle, delimiter="\t") if r]
  out = []
  for s in samples:
    for site in args.sites:
      gene, residue = site.split(":")
      mine = by_site.get((s, gene, residue), [])
      out.append({
          "sample": s, "gene": gene, "residue": residue,
          "raw_residue": residues(mine, "aa_before") if mine else "",
          "default_residue": residues(mine, "aa_after") if mine else "",
          "outcome": outcome(mine)})
  os.makedirs(os.path.dirname(args.out) or ".", exist_ok=True)
  write(args.out, out, ["sample", "gene", "residue", "raw_residue",
                        "default_residue", "outcome"])
  print(f"{len(out)} rows", file=sys.stderr)


if __name__ == "__main__":
  main()
