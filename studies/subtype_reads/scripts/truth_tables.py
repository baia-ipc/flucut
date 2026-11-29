"""Tables of the simulated samples, whose second subtype is known
(column expected_second of subtype_reads.tsv), for each series:

- one_subtype.tsv: the samples with one subtype in the gene (one strain,
  or two strains of the same subtype): how many flucut remarks (above
  its threshold), and the largest numbers seen;
- remarked.tsv: for each pair of strains and minor share, the samples
  above the threshold with the right second subtype (the subtype of the
  minor strain as the second one, or as the leading one in an even
  mix), for the HA and the NA ("-": the pair has one subtype in the
  gene);
- by_fraction.tsv: the same, all pairs together.

Usage:
  truth_tables.py <results dir>
"""

import collections
import os
import sys

import tables_io as io

GENES = ["HA", "NA"]


def right(r):
  """Above the threshold, with the subtype of the minor strain as the
  second one (or as the leading one, in an even mix)."""
  return r["above_threshold"] == "1" and r["expected_second"] in (
      r["second"], r["leading"])


def one_subtype(rows):
  out = []
  for series in io.all_series(rows):
    for gene in GENES:
      values = [r for r in rows if r["series"] == series and
                r["gene"] == gene and r["expected_second"] == "none"]
      if not values:
        continue
      out.append([series, gene, len(values),
                  io.median(int(r["reads"]) for r in values),
                  sum(r["above_threshold"] == "1" for r in values),
                  max(int(r["second_reads"]) for r in values),
                  "%.1f" % max(float(r["second_excess"]) for r in values)])
  return (["series", "gene", "samples", "reads_median", "above_threshold",
           "most_second_reads", "highest_excess"], out)


def remarked(rows, by_pair):
  runs = collections.defaultdict(list)
  for r in rows:
    if r["expected_second"] in ("none", ""):
      continue
    pair = (r["genome"], r["minor_genome"]) if by_pair else ()
    key = (r["series"],) + pair + (io.percent(r["minor_share"]),)
    runs[key + (r["gene"],)].append(right(r))
  keys = sorted({key[:-1] for key in runs},
                key=lambda k: k[:-1] + (-float(k[-1][:-1]),))
  out = []
  for key in keys:
    cells = [runs.get(key + (gene,)) for gene in GENES]
    out.append(list(key) + ["%d/%d" % (sum(c), len(c)) if c else "-"
                            for c in cells])
  return ((["series"] + (["genome", "minor_genome"] if by_pair else []) +
           ["minor_share"] + GENES), out)


def main():
  if len(sys.argv) != 2:
    sys.exit(__doc__)
  results = sys.argv[1]
  rows = io.counted(io.joined(results))
  if not io.is_simulated(rows):
    print("no sample with a known second subtype: no tables",
          file=sys.stderr)
    return
  rows = [r for r in rows if r["expected_second"] != ""]
  io.write(os.path.join(results, "one_subtype.tsv"), *one_subtype(rows))
  io.write(os.path.join(results, "remarked.tsv"), *remarked(rows, True),
           sort=False)
  io.write(os.path.join(results, "by_fraction.tsv"), *remarked(rows, False),
           sort=False)


if __name__ == "__main__":
  main()
