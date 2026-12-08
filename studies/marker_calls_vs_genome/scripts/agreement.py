"""How far flucut and a reference reading agree, per marker and group.

For a dataset whose genome is the consensus of a real run (an agreement
of two ways of reading one sample, not a truth). From marker_calls.tsv:

  agreement_by_marker.tsv   per group (the factor of the dataset) and
                            marker, the number of runs in which
                              agree            both give the same value
                              differ           both give a value, not the
                                               same
                              genome_only      the genome gives a value,
                                               flucut none
                              flucut_only      flucut gives a value, the
                                               genome has no place for
                                               the marker
                              neither          neither gives a value
  disagreements.tsv         one row per run and marker of `differ`,
                            `genome_only` and `flucut_only`: both values,
                            the reads and verdict of flucut, and what the
                            genome has at the site (site_note.py)

Usage: agreement.py <results dir> <sample>=<genome.fasta>...
  (<results dir> holds marker_calls.tsv)
"""

import csv
import os
import sys

from genome_truth import NOT_PLACEABLE
from site_note import site_note

KINDS = ["agree", "differ", "genome_only", "flucut_only", "neither"]
DISAGREEMENT_COLUMNS = ["group", "sample", "marker", "kind", "genome_value",
                        "placement", "flucut_value", "flucut_reads",
                        "flucut_verdict", "genome_site"]


def read_table(path):
  with open(path) as f:
    return list(csv.DictReader(f, delimiter="\t"))


def kind(row):
  """The kind of agreement of one row of marker_calls.tsv."""
  placeable = row["expected"] != NOT_PLACEABLE
  called = row["called"] != ""
  if placeable and called:
    return "agree" if row["called"] == row["expected"] else "differ"
  if placeable:
    return "genome_only"
  return "flucut_only" if called else "neither"


def count(rows):
  """[(group, marker, {kind: n})] in the order of the markers."""
  counts, order = {}, []
  for row in rows:
    key = (row["factor"], row["marker"])
    if key not in counts:
      counts[key] = dict.fromkeys(KINDS, 0)
      order.append(key)
    counts[key][kind(row)] += 1
  return [(g, m, counts[(g, m)]) for g, m in order]


def disagreements(rows, genomes):
  """Rows of disagreements.tsv, with what the genome has at the site."""
  found = []
  for row in rows:
    k = kind(row)
    if k in ("agree", "neither"):
      continue
    note = site_note(genomes[row["sample"]], row["marker"])
    found.append([row["factor"], row["sample"], row["marker"], k,
                  row["expected"], row["placement"], row["called"],
                  row["reads"], row["verdict"], note])
  return sorted(found)


def write(path, header, rows):
  with open(path, "w") as out:
    out.write("\t".join(header) + "\n")
    for row in rows:
      out.write("\t".join(str(x) for x in row) + "\n")


def main(argv):
  if len(argv) < 2:
    sys.exit(__doc__)
  results = argv[0]
  rows = read_table(os.path.join(results, "marker_calls.tsv"))
  genomes = dict(arg.split("=", 1) for arg in argv[1:])
  write(os.path.join(results, "agreement_by_marker.tsv"),
        ["group", "marker", "runs"] + KINDS,
        [[g, m, sum(c.values())] + [c[k] for k in KINDS]
         for g, m, c in count(rows)])
  write(os.path.join(results, "disagreements.tsv"), DISAGREEMENT_COLUMNS,
        disagreements(rows, genomes))


if __name__ == "__main__":
  main(sys.argv[1:])
