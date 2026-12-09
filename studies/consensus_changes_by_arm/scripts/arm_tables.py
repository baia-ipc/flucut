#!/usr/bin/env python3
# (c) 2026 Giorgio Gonnella
"""Readers shared by the scripts that count what an arm changes in the
consensus: the tables of one arm for each sample, and the group of each
sample.

The tables of an arm are in the directory of the sample's default run with
`IRMA-flucut-default` renamed `IRMA-flucut-<arm>` (attribute_changes.arm_dir).
"""

import csv
import os

from attribute_changes import arm_dir, read_changes
from table_by_site import assign_groups, read_rows


def read_table(directory, name):
  """The rows of <directory>/<name> (none if the file is missing)."""
  path = os.path.join(directory, name)
  return read_rows(path) if os.path.exists(path) else None


def arm_rows(directory, arm, name):
  """The rows of <name> (changes.tsv, segments.tsv, markers.tsv) of the arm
  <arm> for the sample whose default run's tables are in <directory>."""
  rows = read_table(arm_dir(directory, arm), name)
  return None if rows is None else [r for r in rows if r["pair"] == arm]


def read_samples(path):
  """The rows of the tab-separated file <path> (without a header) as
  tuples; for the counts: sample, consensus_dir, group."""
  with open(path, newline="") as handle:
    return [tuple(r) for r in csv.reader(handle, delimiter="\t") if r]


def group_of(samples, group_args):
  """{sample: label} for the groups given as label=value."""
  groups = [tuple(g.split("=", 1)) for g in group_args]
  return assign_groups([(s[0], s[2] if len(s) > 2 else "") for s in samples],
                       groups)


def write(path, rows, columns):
  with open(path, "w", newline="") as handle:
    out = csv.DictWriter(handle, columns, delimiter="\t",
                         extrasaction="ignore")
    out.writeheader()
    out.writerows(rows)
