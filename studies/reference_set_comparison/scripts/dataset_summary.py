"""How many samples of a dataset differ, by kind of difference.

Usage:
  python3 dataset_summary.py <differences.tsv>

Output (standard output): one row per comparison and kind of difference:
dataset, comparison (builtin_vs_<set>), difference, samples. `compared` is
the number of samples with both runs; the others count the samples among
them whose subtype, segments found or segments complete changed, whose
written reads, written bases, unknown ends or internal sites differ, with
at least one marker value changed, or with any of these.
"""

import csv
import sys

KINDS = [("subtype_changed", "subtype"),
         ("segments_found_changed", "segments found"),
         ("segments_complete_changed", "segments complete"),
         ("reads_written_difference", "reads written"),
         ("bases_written_difference", "bases written"),
         ("ends_unknown_difference", "ends unknown"),
         ("internal_sites_difference", "internal sites"),
         ("marker_changes", "marker values")]


def differs(row, prefix, column):
  value = row[prefix + column]
  if column.endswith("_changed"):
    return value == "yes"
  return value not in ("NA", "0")


def prefixes(header):
  return [c[:-len("compared")] for c in header if c.endswith("_compared")]


def summarise(header, rows):
  out = [["dataset", "comparison", "difference", "samples"]]
  base = header[2][:-len("_subtype")]
  for prefix in prefixes(header):
    dicts = [dict(zip(header, r)) for r in rows]
    done = [d for d in dicts if d[prefix + "compared"] == "yes"]
    name = "%s_vs_%s" % (base, prefix[:-1])
    dataset = rows[0][0] if rows else "-"
    out.append([dataset, name, "compared", str(len(done))])
    for column, label in KINDS:
      n = sum(differs(d, prefix, column) for d in done)
      out.append([dataset, name, label, str(n)])
    n = sum(any(differs(d, prefix, c) for c, _ in KINDS) for d in done)
    out.append([dataset, name, "any difference", str(n)])
  return out


if __name__ == "__main__":
  with open(sys.argv[1], newline="") as f:
    r = list(csv.reader(f, delimiter="\t"))
  w = csv.writer(sys.stdout, delimiter="\t", lineterminator="\n")
  w.writerows(summarise(r[0], r[1:]))
