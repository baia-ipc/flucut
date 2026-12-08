#!/usr/bin/env python3
"""The samples whose call differs, by group of samples and classifier.

Usage: changes_by_group.py <results/kind dir> <dataset.yaml>

Reads <kind>/calls/calls_sample.tsv, <kind>/segments.tsv and
<kind>/tables/differences.tsv, and the dataset's samples, and writes
<kind>/tables/changes_by_group.tsv: for each pair, each group (the
dataset's column `platform`, and influenza virus A or B, from the IRMA
reference names of the segments; then all samples) and each classifier
(Nextclade, VADR, FluMut):

  samples       samples of the group the classifier applies to
  changed       of these, samples with at least one call of the
                classifier that differs between the arms
  not_applicable  samples of the group it does not apply to (`n/a`)
"""

import os
import sys

from call_tables import read_tsv, write_tsv
from studylib.dataset import Dataset

FIELDS = ["pair", "platform", "virus", "tool", "samples", "changed",
          "not_applicable"]
# the column of calls_sample.tsv that is "n/a" where a tool does not apply
APPLIES = {"Nextclade": "clade", "VADR": None, "FluMut": "flumut_marker_list"}


def groups_of(samples, segments, platform):
  """{sample id: (platform, virus)}"""
  virus = {}
  for row in segments:
    virus[row["sample_id"]] = "B" if row["reference"].startswith("B_") \
        else "A"
  return {s: (platform.get(s, "-"), virus.get(s, "-")) for s in samples}


def rows_of(pair, group, calls, differences, members):
  out = []
  for tool, column in APPLIES.items():
    # a tool applies to a sample unless its call is n/a in both arms
    applies = [s for s in members if column is None
               or any(r[column] != "n/a" for r in calls[(pair, s)])]
    changed = {d["sample_id"] for d in differences
               if d["pair"] == pair and d["tool"] == tool
               and d["sample_id"] in applies}
    out.append(dict(pair=pair, platform=group[0], virus=group[1], tool=tool,
                    samples=len(applies), changed=len(changed),
                    not_applicable=len(members) - len(applies)))
  return out


def main(kind_dir, dataset_path):
  calls_rows = read_tsv(os.path.join(kind_dir, "calls", "calls_sample.tsv"))
  segments = read_tsv(os.path.join(kind_dir, "segments.tsv"))
  differences = read_tsv(os.path.join(kind_dir, "tables", "differences.tsv"))
  platform = {s["sample"]: s.get("platform", "-")
              for s in Dataset(dataset_path).samples}
  rows = []
  for pair in sorted({r["pair"] for r in calls_rows}):
    calls = {}
    for r in calls_rows:
      if r["pair"] == pair:
        calls.setdefault((pair, r["sample_id"]), []).append(r)
    members = groups_of([s for _, s in calls], segments, platform)
    keys = sorted(set(members.values()))
    for group in keys + [("all", "A+B")]:
      ids = [s for s, g in members.items()
             if group == ("all", "A+B") or g == group]
      rows += rows_of(pair, group, calls, differences, ids)
  write_tsv(os.path.join(kind_dir, "tables", "changes_by_group.tsv"),
            FIELDS, rows)


if __name__ == "__main__":
  main(*sys.argv[1:3])
