"""One row per sample and reference set: what flucut reported.

Usage:
  python3 per_sample_table.py <dataset name> <sets.tsv> <samples.tsv> \
      <flucut dir>

sets.tsv: name, option, viruses (tab-separated; "-" for an empty option,
viruses: the viruses the set is run on, "any" for all). samples.tsv: the
samples in its first column. The run of a sample with a set is
<flucut dir>/<set>/<sample>/flucut_summary.json and <sample>.log beside it.

A sample is not run with a set that is for other viruses than the one the
first set (the built-in references) found in it (a sample where it found
none is run with every set): its row has status `skipped_virus` and no
values. Otherwise `status` is `run`, or `missing`
where there is no summary.

Output (standard output): the table with the columns of summary_fields
and one column marker_<name> per marker, the value called in it.
"""

import csv
import os
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))

import summary_fields as sf  # noqa: E402

HEAD = ["dataset", "sample", "reference_set", "status"]


def read_sets(path):
  sets = []
  with open(path) as f:
    for line in f:
      name, option, viruses = line.rstrip("\n").split("\t")
      sets.append((name, viruses.split()))
  return sets


def run_paths(flucut_dir, name, sample):
  base = os.path.join(flucut_dir, name, sample)
  return os.path.join(base, "flucut_summary.json"), base + ".log"


def allowed(viruses, found):
  return "any" in viruses or found in viruses or found == "-"


def sample_rows(dataset, sample, sets, flucut_dir):
  """the rows (dicts, with a "markers" dict) of one sample, one per set"""
  rows, found = [], None
  for name, viruses in sets:
    summary_path, log_path = run_paths(flucut_dir, name, sample)
    row = {"dataset": dataset, "sample": sample, "reference_set": name,
           "markers": {}}
    if found is not None and not allowed(viruses, found):
      row["status"] = "skipped_virus"
    elif not os.path.exists(summary_path):
      row["status"] = "missing"
    else:
      summary = sf.load(summary_path)
      log = open(log_path).read() if os.path.exists(log_path) else ""
      row.update(sf.row(summary, log))
      row["markers"] = sf.markers(summary)
      row["status"] = "run"
      if found is None:
        found = sf.virus(summary)
    rows.append(row)
  return rows


def table(rows):
  names = []
  for r in rows:
    names += [m for m in r["markers"] if m not in names]
  header = HEAD + [c for c in sf.COLUMNS] + ["marker_" + m for m in names]
  out = [header]
  for r in rows:
    cells = [r.get(c, sf.NA) for c in HEAD + sf.COLUMNS]
    cells += [r["markers"].get(m, "-") if r["status"] == "run" else sf.NA
              for m in names]
    out.append([str(c) for c in cells])
  return out


if __name__ == "__main__":
  dataset, sets_path, samples_path, flucut_dir = sys.argv[1:5]
  sets = read_sets(sets_path)
  with open(samples_path) as f:
    samples = [line.split("\t")[0].rstrip("\n") for line in f if line.strip()]
  all_rows = []
  for s in samples:
    all_rows += sample_rows(dataset, s, sets, flucut_dir)
  w = csv.writer(sys.stdout, delimiter="\t", lineterminator="\n")
  w.writerows(table(all_rows))
