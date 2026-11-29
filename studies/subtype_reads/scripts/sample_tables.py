"""Tables of what flucut reports, for any dataset:

- by_gene.tsv: for each series and gene, the samples, those with reads
  counted, the reads with several voting probes (median and range), the
  samples by reads of a second subtype (none, 1, 2, 3 or more), those
  above the threshold of the remark, and those with a distant reference;
- second_subtype_samples.tsv: the samples with at least one read of a
  second subtype in the HA or the NA;
- by_run.tsv (datasets with a `run` column): for each run, its samples,
  the leading HA and NA subtypes of its samples and the second subtypes
  seen in them (reads), and the samples above the threshold; to see
  whether the samples of a run show each other's subtypes.

Usage:
  sample_tables.py <results dir>
"""

import collections
import os
import sys

import tables_io as io

GENES = ["HA", "NA"]


def flag(r, key):
  return r.get(key) == "1"


def by_gene(rows):
  out = []
  for series in io.all_series(rows):
    for gene in GENES:
      values = [r for r in rows if r["series"] == series and
                r["gene"] == gene]
      counted = io.counted(values)
      if not counted:
        continue
      reads = [int(r["reads"]) for r in counted]
      second = [int(r["second_reads"]) for r in counted]
      out.append([series, gene, len(values), len(counted),
                  io.median(reads), min(reads), max(reads)] +
                 [sum(n == k for n in second) for k in (0, 1, 2)] +
                 [sum(n >= 3 for n in second),
                  sum(flag(r, "above_threshold") for r in counted),
                  sum(flag(r, "distant_reference") for r in counted)])
  return (["series", "gene", "samples", "with_reads_counted",
           "reads_median", "reads_min", "reads_max",
           "second_reads_0", "second_reads_1", "second_reads_2",
           "second_reads_3_or_more", "above_threshold",
           "distant_reference"], out)


def with_second(rows):
  out = []
  for r in io.counted(rows):
    if int(r["second_reads"]) == 0:
      continue
    out.append([r["series"], r["sample"], r.get("subtype", ""),
                r["gene"], r["leading"], r["second"], r["reads"],
                r["leading_reads"], r["second_reads"],
                r["second_expected"], r["second_share"],
                r["above_threshold"], r["scattered_share"],
                r["distant_reference"]])
  return (["series", "sample", "subtype", "gene", "leading",
           "second", "reads", "leading_reads", "second_reads",
           "second_expected", "excess_share", "above_threshold",
           "scattered_share", "distant_reference"], out)


def by_run(rows):
  runs = collections.defaultdict(lambda: {"samples": set(),
                                          "named": collections.Counter(),
                                          "second": collections.Counter(),
                                          "above": set()})
  for r in rows:
    run = runs[(r["series"], r["run"])]
    run["samples"].add(r["sample"])
    if r["reads"] == "":
      continue
    run["named"][r["leading"]] += 1
    if int(r["second_reads"]) > 0:
      run["second"][r["second"]] += int(r["second_reads"])
      if flag(r, "above_threshold"):
        run["above"].add(r["sample"])
  out = []
  for (series, name), run in runs.items():
    out.append([series, name, len(run["samples"]),
                ", ".join("%s (%d)" % kv for kv in sorted(
                    run["named"].items())),
                ", ".join("%s (%d)" % kv for kv in sorted(
                    run["second"].items())) or "none",
                len(run["above"])])
  return (["series", "run", "samples", "leading_subtypes",
           "second_subtypes_reads", "samples_above_threshold"], out)


def main():
  if len(sys.argv) != 2:
    sys.exit(__doc__)
  results = sys.argv[1]
  rows = io.joined(results)
  io.write(os.path.join(results, "by_gene.tsv"), *by_gene(rows))
  io.write(os.path.join(results, "second_subtype_samples.tsv"),
           *with_second(rows))
  if rows and "run" in rows[0]:
    io.write(os.path.join(results, "by_run.tsv"), *by_run(rows))


if __name__ == "__main__":
  main()
