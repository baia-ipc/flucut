"""Summary tables of marker_calls.tsv and subtype_calls.tsv.

  marker_by_factor.tsv      per marker and factor: the samples and the
                            outcomes (all samples of the dataset)
  marker_by_depth.tsv       per marker and number of pairs: the outcomes
                            of the series genomes at the full read length
  marker_by_read_length.tsv per marker and read length: the same at the
                            base number of pairs
  subtype_by_factor.tsv     per factor and gene: the outcomes of the
                            subtype call
  subtype_by_depth.tsv      per gene and number of pairs: the same for the
  subtype_by_read_length.tsv  series genomes (by read length: at the base
                            number of pairs)
  mixtures.tsv              per mixture: what flucut names (the HA and the
                            NA as those of the major or the minor genome)
                            and remarks
  smallest_complete.tsv     per marker, the smallest number of pairs and
                            the smallest read length from which every
                            placeable series genome is called correctly

Usage: summaries.py <results dir> <base pairs> <full read length>
  (reads marker_calls.tsv and subtype_calls.tsv of <results dir>)
"""

import csv
import os
import sys

from flucut_calls import split_subtype

OUTCOMES = ["correct", "wrong", "not called", "not placeable"]
COUNT_COLUMNS = ["samples", "correct", "wrong", "not_called",
                 "not_placeable"]


def read_table(path):
  with open(path) as f:
    return list(csv.DictReader(f, delimiter="\t"))


def write_table(path, header, rows):
  with open(path, "w") as out:
    out.write("\t".join(header) + "\n")
    for row in rows:
      out.write("\t".join(str(x) for x in row) + "\n")


def counts(rows, column):
  """[samples, correct, wrong, not called, not placeable] of the rows."""
  found = [sum(r[column] == o for r in rows) for o in OUTCOMES]
  return [len(rows)] + found


def grouped(rows, keys):
  """{key tuple: rows}, in the order the keys first appear."""
  groups = {}
  for r in rows:
    groups.setdefault(tuple(r[k] for k in keys), []).append(r)
  return groups


def by_keys(rows, keys, header_keys, column="outcome"):
  table = []
  for key, group in grouped(rows, keys).items():
    table.append(list(key) + counts(group, column))
  return header_keys + COUNT_COLUMNS, table


def series_rows(rows, factors, pairs=None, read_length=None):
  return [r for r in rows if r["series"] == "yes"
          and r["factor"] in factors
          and (pairs is None or r["pairs"] == pairs)
          and (read_length is None or r["read_length"] == read_length)]


def numeric_key(table, position):
  return sorted(table, key=lambda r: (r[0], int(r[position])))


def smallest_complete(rows, column, markers):
  """{marker: smallest value of `column` from which every placeable
  genome is correct at it and above}, or "none"."""
  found = {}
  for marker in markers:
    mine = [r for r in rows if r["marker"] == marker
            and r["outcome"] != "not placeable"]
    values = sorted({int(r[column]) for r in mine})
    best = "none"
    for v in reversed(values):
      if all(r["outcome"] == "correct" for r in mine
             if int(r[column]) == v):
        best = v
      else:
        break
    found[marker] = best if mine else "not placeable"
  return found


def named_as(called, major, minor):
  """major or minor: the genome whose subtype flucut named; else other."""
  if called == major:
    return "major"
  return "minor" if called == minor else "other"


def mixture_rows(subtypes):
  rows = []
  for r in subtypes:
    if r["factor"] != "mixture":
      continue
    called = split_subtype(r["called"])
    major = split_subtype(r["expected"])
    minor = split_subtype(r["minor_subtype"])
    rows.append([r["sample"], r["genome"], r["expected"], r["minor_genome"],
                 r["minor_subtype"], r["minor_fraction"], r["called"],
                 named_as(called[0], major[0], minor[0]),
                 named_as(called[1], major[1], minor[1]),
                 r["second_ha_remarked"], r["second_ha"],
                 r["second_na_remarked"], r["second_na"]])
  return rows


def main(argv):
  if len(argv) != 3:
    sys.exit(__doc__)
  out, base_pairs, full = argv
  markers = read_table(os.path.join(out, "marker_calls.tsv"))
  subtypes = read_table(os.path.join(out, "subtype_calls.tsv"))
  names = list(grouped(markers, ["marker"]).keys())
  names = [n[0] for n in names]

  header, table = by_keys(markers, ["marker", "factor"],
                          ["marker", "factor"])
  write_table(os.path.join(out, "marker_by_factor.tsv"), header, table)

  rows = series_rows(markers, ("base", "depth"), read_length=full)
  header, table = by_keys(rows, ["marker", "pairs"], ["marker", "pairs"])
  write_table(os.path.join(out, "marker_by_depth.tsv"), header,
              numeric_key(table, 1))
  by_depth = smallest_complete(rows, "pairs", names)

  rows = series_rows(markers, ("base", "read_length"), pairs=base_pairs)
  header, table = by_keys(rows, ["marker", "read_length"],
                          ["marker", "read_length"])
  write_table(os.path.join(out, "marker_by_read_length.tsv"), header,
              numeric_key(table, 1))
  by_length = smallest_complete(rows, "read_length", names)
  write_table(os.path.join(out, "smallest_complete.tsv"),
              ["marker", "smallest_pairs", "smallest_read_length"],
              [[n, by_depth[n], by_length[n]] for n in names])

  long_rows = []
  for gene in ("ha", "na"):
    for r in subtypes:
      long_rows.append({"gene": gene.upper(), "factor": r["factor"],
                        "outcome": r[gene + "_outcome"]})
  header, table = by_keys(long_rows, ["factor", "gene"], ["factor", "gene"])
  write_table(os.path.join(out, "subtype_by_factor.tsv"), header, table)
  genes = [{**r, "gene": g, "outcome": r[g.lower() + "_outcome"]}
           for g in ("HA", "NA") for r in subtypes]
  for name, rows, key in [
      ("depth", series_rows(genes, ("base", "depth"), read_length=full),
       "pairs"),
      ("read_length", series_rows(genes, ("base", "read_length"),
                                  pairs=base_pairs), "read_length")]:
    header, table = by_keys(rows, ["gene", key], ["gene", key])
    write_table(os.path.join(out, "subtype_by_%s.tsv" % name), header,
                numeric_key(table, 1))

  write_table(os.path.join(out, "mixtures.tsv"),
              ["sample", "major_genome", "major_subtype", "minor_genome",
               "minor_subtype", "minor_fraction", "called", "ha_named_as",
               "na_named_as", "second_ha_remarked", "second_ha",
               "second_na_remarked", "second_na"], mixture_rows(subtypes))


if __name__ == "__main__":
  main(sys.argv[1:])
