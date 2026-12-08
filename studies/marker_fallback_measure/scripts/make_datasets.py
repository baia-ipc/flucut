#!/usr/bin/env python3
"""The datasets whose truth is read from the IRMA consensus, as one
sample table each, with the output folder of every flucut build.

Usage: make_datasets.py <settings.yaml> <datasets dir> <output dir>
                        <build> ...

<datasets dir>: code/datasets. For each dataset of `consensus_truth` in
the settings, writes <output dir>/datasets/<name>/dataset.yaml and
samples.tsv: the samples of the datasets it is made from (a sample
listed twice is taken from the first), with the columns the run step of
reference_set_comparison and published_tools_comparison read (sample,
reads_1, reads_2, flucut_options, platform, irma_dir), the subtype the
sample table gives (B for an influenza B sample) and
flucut_<build>_dir, the folder of the run of each build
(<output dir>/runs/<build>/<name>/work/flucut/builtin/<sample>).
"""

import csv
import os
import sys

import yaml

COLUMNS = ["sample", "reads_1", "reads_2", "flucut_options", "platform",
           "irma_dir", "source_dataset", "subtype"]


def read_table(path):
  with open(path, newline="") as f:
    return list(csv.DictReader(f, delimiter="\t"))


def irma_of(row, irma):
  """the IRMA folder of a sample: a column of its table, or a path"""
  if "{sample}" in irma:
    return irma.format(sample=row["sample"])
  return row.get(irma, "")


def merged_rows(datasets_dir, sources, irma):
  """the samples of the datasets <sources>, each once"""
  seen, rows = set(), []
  for source in sources:
    for row in read_table(os.path.join(datasets_dir, source, "samples.tsv")):
      if row["sample"] in seen:
        continue
      seen.add(row["sample"])
      out = {c: row.get(c, "") for c in COLUMNS}
      out["irma_dir"] = irma_of(row, irma)
      out["source_dataset"] = source
      rows.append(out)
  return rows


def flucut_dir(out_dir, build, name, sample):
  return os.path.join(out_dir, "runs", build, name, "work", "flucut",
                      "builtin", sample)


def write_dataset(path, name, sources, tools, rows, builds, out_dir):
  os.makedirs(path, exist_ok=True)
  columns = COLUMNS + ["flucut_%s_dir" % b for b in builds]
  with open(os.path.join(path, "samples.tsv"), "w", newline="") as f:
    w = csv.writer(f, delimiter="\t", lineterminator="\n")
    w.writerow(columns)
    for row in rows:
      w.writerow([row[c] for c in COLUMNS] +
                 [flucut_dir(out_dir, b, name, row["sample"])
                  for b in builds])
  definition = {
      "name": name,
      "description": "the samples of %s, run with each flucut build of "
                     "marker_fallback_measure" % ", ".join(sources),
      "virus": "A", "samples": "samples.tsv", "tools": tools}
  with open(os.path.join(path, "dataset.yaml"), "w") as f:
    yaml.safe_dump(definition, f, sort_keys=False)


def main(argv):
  if len(argv) < 5:
    sys.exit(__doc__)
  settings_path, datasets_dir, out_dir = argv[1:4]
  builds = argv[4:]
  with open(settings_path) as f:
    settings = yaml.safe_load(f)
  out_dir = os.path.abspath(out_dir)
  for name, spec in settings["consensus_truth"].items():
    rows = merged_rows(datasets_dir, spec["from"], spec["irma"])
    write_dataset(os.path.join(out_dir, "datasets", name), name,
                  spec["from"], settings["tools"], rows, builds, out_dir)
    print("%s: %d samples" % (name, len(rows)))


if __name__ == "__main__":
  main(sys.argv)
