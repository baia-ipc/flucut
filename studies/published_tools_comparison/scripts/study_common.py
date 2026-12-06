"""What the scripts of this evaluation share: the key of a sample in the
tools' files, and the reading of the settings and of tab-separated
tables."""

import csv

import yaml


def sample_key(sample):
  """the name of a sample in the FASTA headers and the tools' tables; the
  tools read <sample>_<segment>, so a slash of the sample name is
  replaced"""
  return sample.replace("/", "_")


def load_settings(path):
  with open(path) as f:
    return yaml.safe_load(f) or {}


def read_rows(path):
  """the rows of a tab-separated table as dicts of strings (no NA
  conversion: NA is a segment name)"""
  with open(path, newline="") as f:
    return list(csv.DictReader(f, delimiter="\t"))


def write_rows(path, columns, rows):
  with open(path, "w", newline="") as f:
    w = csv.DictWriter(f, fieldnames=columns, delimiter="\t",
                       extrasaction="ignore", lineterminator="\n")
    w.writeheader()
    for row in rows:
      w.writerow(row)


def counts(rows, columns):
  """{values of <columns>: number of rows}, sorted by the values"""
  out = {}
  for row in rows:
    key = tuple(row[c] for c in columns)
    out[key] = out.get(key, 0) + 1
  return dict(sorted(out.items()))
