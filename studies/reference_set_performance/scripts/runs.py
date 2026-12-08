"""The runs of a dataset: the sets, the samples with a truth, and the
summary each run left."""

import csv
import os


def read_table(path):
  with open(path, newline="") as handle:
    return list(csv.DictReader(handle, delimiter="\t"))


def write_table(path, header, rows):
  with open(path, "w") as out:
    out.write("\t".join(header) + "\n")
    for row in rows:
      out.write("\t".join("" if x is None else
                          ("%.4f" % x if isinstance(x, float) else str(x))
                          for x in row) + "\n")


def set_names(work):
  """The names of the sets, in the order of work/sets.tsv."""
  with open(os.path.join(work, "sets.tsv")) as handle:
    return [line.split("\t")[0] for line in handle if line.strip()]


def summary_path(work, name, sample):
  return os.path.join(work, "flucut", name, sample, "flucut_summary.json")


def load(work, name, sample):
  """The summary of a run, or None where the run left none (flucut failed,
  or a set not run on that sample)."""
  path = summary_path(work, name, sample)
  if not os.path.exists(path):
    return None
  import calls   # puts the scripts of marker_calls_vs_genome on the path
  data_root = os.environ.get("DATA_ROOT") or os.getcwd()
  return calls.read(path, data_root)
