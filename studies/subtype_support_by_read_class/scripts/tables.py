"""The tables of the evaluation, sorted:

- best_match_by_class.tsv: for each sample, read class and gene (HA,
  NA), the reads whose best alignment in the panel is of each subtype,
  with their median identity and the median share of the read aligned;
- subtype_support.tsv: the tables of subtype_support.py (each subtype
  measured on its own), for every sample, read class and gene;
- flucut_calls.tsv: what flucut names for each sample, with the reads
  behind the HA and NA subtype, the reads of a second subtype and the
  scattered reads, and its flags.

Usage:
  tables.py <samples> <map dir> <support dir> <flucut dir> <results dir>

<samples>: a file with one sample per line.
"""

import csv
import glob
import json
import os
import statistics
import sys

from predictions_eval.flucut_names import present_name

GENES = ("HA", "NA")


def best_match_rows(mapdir, sample):
  for path in sorted(glob.glob(os.path.join(mapdir, sample, "*.best.tsv"))):
    read_class = present_name(os.path.basename(path)[:-len(".best.tsv")])
    groups = {}
    with open(path) as f:
      for r in csv.DictReader(f, delimiter="\t"):
        if r["gene"] in GENES:
          groups.setdefault((r["gene"], r["subtype"]), []).append(
              (float(r["identity"]), float(r["read_share"])))
    for (gene, subtype), values in groups.items():
      yield [sample, read_class, gene, subtype, len(values),
             "%.4f" % statistics.median(v[0] for v in values),
             "%.4f" % statistics.median(v[1] for v in values)]


def support_rows(supportdir, sample):
  for path in sorted(glob.glob(os.path.join(supportdir, sample, "*.tsv"))):
    read_class, _ = os.path.basename(path)[:-len(".tsv")].rsplit(".", 1)
    read_class = present_name(read_class)
    with open(path) as f:
      reader = csv.reader(f, delimiter="\t")
      next(reader)
      for row in reader:
        yield [sample, read_class] + row


def flucut_rows(flucutdir, sample):
  with open(os.path.join(flucutdir, sample, "flucut_summary.json")) as f:
    data = json.load(f)
  info = (data.get("all") or data["groups"][0])["sample"]
  counts = info.get("subtype_reads") or {}
  for gene in GENES:
    e = counts.get(gene.lower())
    if not e:
      continue
    yield [sample, info.get("subtype") or "none", info.get("state", ""),
           gene, e["leading"], e["leading_reads"], e["reads"],
           e["second"] or "none", e["second_reads"],
           int(e["above_threshold"]), e.get("scattered_reads", ""),
           e.get("scattered_share", ""),
           int(e["distant_reference"]) if "distant_reference" in e else "",
           ",".join(info.get("flags", []))]


def write(path, header, rows):
  rows = sorted([str(v) for v in row] for row in rows)
  with open(path, "w") as f:
    f.write("\t".join(header) + "\n")
    for row in rows:
      f.write("\t".join(row) + "\n")


def main():
  if len(sys.argv) != 6:
    sys.exit(__doc__)
  samples, mapdir, supportdir, flucutdir, results = sys.argv[1:]
  with open(samples) as f:
    names = [line.strip() for line in f if line.strip()]
  write(os.path.join(results, "best_match_by_class.tsv"),
        ["sample", "read_class", "gene", "subtype", "reads",
         "identity_median", "read_share_median"],
        [r for s in names for r in best_match_rows(mapdir, s)])
  write(os.path.join(results, "subtype_support.tsv"),
        ["sample", "read_class", "gene", "subtype", "reads_in",
         "reads_aligned", "aligned_share", "identity_median",
         "read_share_median", "best_record", "record_length",
         "covered_10x"],
        [r for s in names for r in support_rows(supportdir, s)])
  write(os.path.join(results, "flucut_calls.tsv"),
        ["sample", "subtype", "state", "gene", "leading", "leading_reads",
         "reads", "second", "second_reads", "second_above_threshold",
         "scattered_reads", "scattered_share", "distant_reference",
         "flags"],
        [r for s in names for r in flucut_rows(flucutdir, s)])


if __name__ == "__main__":
  main()
