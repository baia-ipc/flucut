"""Compare rules for the remark of a second subtype on the simulated
samples.

A rule asks the excess of the second subtype (its reads beyond those
expected by chance) to be at least a number of reads and at least a
share of the reads with several voting probes. For each series, gene
and rule, counted:

- the samples with one subtype in the gene that the rule remarks (false
  remarks), and
- the samples with two subtypes that it remarks with the right second
  subtype, by minor share.

The remark is computed here from the excess and the reads of each
sample, not taken from flucut, so that rules other than the one built
into it are compared. The rules are the settings `min_excess` and
`min_share` (every combination).

Usage:
  threshold_scan.py <results dir> <min_excess,...> <min_share,...>
"""

import os
import sys

import tables_io as io
import truth_tables


def remarked(r, min_excess, min_share):
  excess = float(r["second_excess"])
  return excess >= min_excess and excess >= min_share * int(r["reads"])


def right(r):
  return r["expected_second"] in (r["second"], r["leading"])


def scan(rows, min_excess, min_share):
  shares = sorted({r["minor_share"] for r in rows
                   if r["expected_second"] != "none"},
                  key=float, reverse=True)
  out = []
  for series in io.all_series(rows):
    for gene in truth_tables.GENES:
      of_gene = [r for r in rows if r["series"] == series and
                 r["gene"] == gene]
      if not of_gene:
        continue
      one = [r for r in of_gene if r["expected_second"] == "none"]
      two = {s: [r for r in of_gene if r["expected_second"] != "none"
                 and r["minor_share"] == s] for s in shares}
      reads = io.median(int(r["reads"]) for r in of_gene)
      for e in min_excess:
        for s in min_share:
          row = [series, gene, reads, e, s, "%d/%d" % (
              sum(remarked(r, e, s) for r in one), len(one))]
          for share in shares:
            row.append("%d/%d" % (
                sum(remarked(r, e, s) and right(r) for r in two[share]),
                len(two[share])))
          out.append(row)
  header = (["series", "gene", "reads_median", "min_excess", "min_share",
             "one_subtype_remarked"] +
            ["minor_" + io.percent(share) for share in shares])
  return header, out


def numbers(text):
  return [float(x) for x in text.split(",") if x]


def main():
  if len(sys.argv) != 4:
    sys.exit(__doc__)
  results = sys.argv[1]
  rows = io.counted(io.joined(results))
  if not io.is_simulated(rows):
    print("no sample with a known second subtype: no scan",
          file=sys.stderr)
    return
  rows = [r for r in rows if r["expected_second"] != ""]
  header, out = scan(rows, numbers(sys.argv[2]), numbers(sys.argv[3]))
  io.write(os.path.join(results, "threshold_scan.tsv"), header, out,
           sort=False)


if __name__ == "__main__":
  main()
