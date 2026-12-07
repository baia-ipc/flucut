"""Compare what flucut calls with what the genome says.

Two tables:

  marker_calls.tsv    a row per sample and marker (the nine markers and the
                      cleavage site): the expected value (genome_truth.py),
                      the value called, the reads and the verdict, the
                      outcome; for a mixture also the expected value of
                      the minor genome and the share of the reads
                      carrying it
  subtype_calls.tsv   a row per sample: the subtype named for the HA and
                      the NA against the expected one, the outcome of
                      each, and whether flucut remarks a second subtype

Outcomes: correct (the value is the expected one), wrong (another value),
not called (flucut gives no value), not placeable (the genome has no
place for the marker: whatever flucut says).

Usage: compare.py <samples.tsv> <expected.tsv> <flucut dir> <out dir>
  (<flucut dir>/<sample>/flucut_summary.json; expected.tsv of
  genome_truth.py, the minor genome of a mixture as <sample>@minor)
"""

import csv
import os
import sys

from flucut_calls import GENES, read_summary
from genome_truth import NOT_PLACEABLE

SAMPLE_COLUMNS = ["sample", "genome", "factor", "series", "pairs",
                  "read_length"]
MARKER_COLUMNS = SAMPLE_COLUMNS + [
    "marker", "expected", "placement", "called", "reads", "verdict",
    "outcome", "minor_expected", "minor_share"]
SUBTYPE_COLUMNS = SAMPLE_COLUMNS + [
    "minor_genome", "minor_fraction", "minor_subtype", "expected",
    "called", "ha_expected", "ha_called", "ha_outcome", "na_expected",
    "na_called", "na_outcome", "second_ha_remarked", "second_ha",
    "second_na_remarked", "second_na"]


def outcome(expected, called):
  """correct, wrong, not called or not placeable."""
  if expected == NOT_PLACEABLE:
    return "not placeable"
  if called is None:
    return "not called"
  return "correct" if called == expected else "wrong"


def read_table(path):
  with open(path) as f:
    return list(csv.DictReader(f, delimiter="\t"))


def expected_by_sample(path):
  """{sample: {marker: row}} of the expected table."""
  found = {}
  for row in read_table(path):
    found.setdefault(row["sample"], {})[row["marker"]] = row
  return found


def marker_rows(sample, calls, expected, minor):
  rows = []
  head = [sample[c] for c in SAMPLE_COLUMNS]
  for marker, truth in expected.items():
    call = calls.get(marker, {"value": None, "reads": 0, "verdict": "",
                              "values": {}})
    minor_value = minor[marker]["expected"] if minor else ""
    share = ""
    if minor and minor_value != NOT_PLACEABLE:
      share = "%.4f" % call["values"].get(minor_value, 0)
    rows.append(head + [
        marker, truth["expected"], truth["placement"],
        "" if call["value"] is None else call["value"], call["reads"],
        call["verdict"], outcome(truth["expected"], call["value"]),
        minor_value, share])
  return rows


def subtype_row(sample, summary):
  head = [sample[c] for c in SAMPLE_COLUMNS]
  expected = {"HA": sample["expected_subtype_ha"],
              "NA": sample["expected_subtype_na"]}
  called = {"HA": summary["ha"], "NA": summary["na"]}
  second = {"HA": summary["second_ha"], "NA": summary["second_na"]}
  row = head + [sample["minor_genome"], sample["minor_fraction"],
                sample["minor_subtype"], sample["subtype"],
                summary["subtype"]]
  for gene in GENES:
    row += [expected[gene], called[gene] or "",
            outcome(expected[gene], called[gene])]
  for gene in GENES:
    row += [int(second[gene][0]), second[gene][1]]
  return row


def main(argv):
  if len(argv) != 4:
    sys.exit(__doc__)
  samples, expected_path, flucut_dir, out_dir = argv
  expected = expected_by_sample(expected_path)
  markers_out, subtype_out = [], []
  for sample in read_table(samples):
    name = sample["sample"]
    summary = read_summary(os.path.join(flucut_dir, name,
                                        "flucut_summary.json"))
    markers_out += marker_rows(sample, summary["markers"], expected[name],
                               expected.get(name + "@minor"))
    subtype_out.append(subtype_row(sample, summary))
  for file, columns, rows in [("marker_calls.tsv", MARKER_COLUMNS,
                               markers_out),
                              ("subtype_calls.tsv", SUBTYPE_COLUMNS,
                               subtype_out)]:
    with open(os.path.join(out_dir, file), "w") as out:
      out.write("\t".join(columns) + "\n")
      for row in sorted(rows, key=lambda r: [str(x) for x in r[:1]]):
        out.write("\t".join(str(x) for x in row) + "\n")


if __name__ == "__main__":
  main(sys.argv[1:])
