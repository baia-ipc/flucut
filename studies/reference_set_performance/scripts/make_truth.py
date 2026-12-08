#!/usr/bin/env python3
"""
The truth of each sample of a dataset: the expected subtype of the HA and
the NA, and the expected value of each marker.

Usage:
    make_truth.py <dataset.yaml> <settings.yaml> <repo> <work-dir>

Three kinds of truth, by what the dataset gives:

- `genome_path` (with expected_subtype_ha, expected_subtype_na): the
  genome of the sample, read for the markers by genome_truth.py of
  marker_calls_vs_genome (which does not use flucut's code);
- `truth`, a directory with genome.fasta (or the genome of the sample in
  references/<dataset>/<sample>/), and no genome_path: the same, with the
  subtype of settings.yaml (`truth_directory_genome`);
- a table of FluMut readings named in settings.yaml
  (`marker_truth_tables`, by dataset name): the residues FluMut reads in
  the IRMA consensus of each sample; the subtype is the sheet's. The
  reading of a position FluMut cannot read ('?', '-', 'X', '*') is not a
  truth ("not placeable"); `frameshift` is 1 where FluMut warns that the
  consensus is shifted before the position.

Writes <work-dir>/expected_subtype.tsv (sample, ha, na) and
<work-dir>/expected_markers.tsv (sample, marker, expected, placement,
note, frameshift).
"""

import csv
import os
import sys

import yaml

sys.path.insert(0, os.path.join(os.path.dirname(__file__)))
from studylib.dataset import Dataset  # noqa: E402

NOT_PLACEABLE = "not placeable"
UNREADABLE = set("?-X*")
MARKER_FIELDS = ["sample", "marker", "expected", "placement", "note",
                 "frameshift"]


def split_subtype(name):
  """('H5', 'N1') of 'H5N1'; ('', '') of an empty name."""
  h, _, n = name.partition("N")
  return (h, "N" + n) if h and n else ("", "")


def tool_truth(rows):
  """Marker rows of the FluMut readings: [sample, marker, expected,
  placement, note, frameshift]. One reading of each sample and marker (the
  tool reads the consensus, whatever flucut reads)."""
  seen, out = set(), []
  for r in rows:
    key = (r["sample"], r["marker"])
    if r["tool"] != "FluMut" or r["flucut_source"] != "reads" \
            or key in seen:
      continue
    seen.add(key)
    value = r["tool_value"]
    usable = value != "" and not (set(value) & UNREADABLE)
    out.append([r["sample"], r["marker"],
                value if usable else NOT_PLACEABLE, "flumut",
                "" if usable else "FluMut reads '%s'" % value,
                r["frameshift_before"] or "0"])
  return out


def simulated_genome(dataset, row):
  """genome.fasta in the truth directory of the sample, else the genome of
  its dataset in references/<dataset>/<sample>/."""
  own = os.path.join(row["truth"], "genome.fasta")
  return own if os.path.exists(own) else dataset.in_data(
      os.path.join("references", dataset.name, row["sample"], "genome.fasta"))


def genome_paths(dataset, settings):
  """({sample: genome fasta}, {sample: (ha, na)}) of a dataset with a
  genome per sample."""
  paths, subtypes = {}, {}
  default = settings.get("truth_directory_genome") or {}
  for row in dataset.samples:
    if row.get("genome_path"):
      paths[row["sample"]] = row["genome_path"]
      subtypes[row["sample"]] = (row.get("expected_subtype_ha", ""),
                                 row.get("expected_subtype_na", ""))
    else:
      paths[row["sample"]] = simulated_genome(dataset, row)
      subtypes[row["sample"]] = (default["expected_subtype_ha"],
                                 default["expected_subtype_na"])
  return paths, subtypes


def genome_markers(repo, paths, virus):
  scripts = os.path.join(repo, "studies", "marker_calls_vs_genome", "scripts")
  sys.path.insert(0, scripts)
  import genome_truth
  markers, site = genome_truth.load_definitions(
      os.path.join(repo, "metadata", "markers.yaml"))
  rows = []
  for sample, fasta in sorted(paths.items()):
    for row in genome_truth.genome_rows(sample, fasta, markers, site,
                                        virus):
      rows.append(row + ["0"])
  return rows


def write(path, header, rows):
  with open(path, "w") as out:
    out.write("\t".join(header) + "\n")
    for row in rows:
      out.write("\t".join(row) + "\n")


def main(argv):
  if len(argv) != 4:
    sys.exit(__doc__)
  dataset_path, settings_path, repo, work = argv
  dataset = Dataset(dataset_path)
  with open(settings_path) as handle:
    settings = yaml.safe_load(handle)
  tables = settings.get("marker_truth_tables") or {}
  if dataset.name in tables:
    with open(dataset.in_data(tables[dataset.name])) as handle:
      markers = tool_truth(csv.DictReader(handle, delimiter="\t"))
    subtypes = {r["sample"]: split_subtype(r["subtype"].partition("+")[0])
                for r in dataset.samples}
  else:
    paths, subtypes = genome_paths(dataset, settings)
    markers = genome_markers(repo, paths, dataset.virus)
  write(os.path.join(work, "expected_markers.tsv"), MARKER_FIELDS, markers)
  write(os.path.join(work, "expected_subtype.tsv"), ["sample", "ha", "na"],
        [[s, *subtypes[s]] for s in sorted(subtypes)])


if __name__ == "__main__":
  main(sys.argv[1:])
