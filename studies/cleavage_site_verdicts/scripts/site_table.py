#!/usr/bin/env python3
"""What flucut read at the cleavage site of every sample, as two tables.

sites.tsv          one row per sample: what the dataset says about it,
                   what the consensus readings table says where the
                   dataset gives one, and what flucut reported (fc_*)
site_readings.tsv  the readings flucut found in the reads of each
                   sample, most frequent first

Usage:
    site_table.py <results dir>
"""

import json
import os
import sys

import run_files
from studylib.dataset import DatasetError
from studylib.tables import read_tsv, write_tsv

# what is taken from the cleavage_site object of flucut's summary
SITE_FIELDS = [
    "verdict", "reads", "reads_searched", "support", "motif_reads",
    "control_reads", "control_support", "protein", "motif", "reads_as",
    "basic_residues", "multibasic_share", "fusion_peptide",
    "fusion_peptide_reads", "fusion_peptide_support",
    "reference_fusion_peptide", "reference_site",
    "disagrees_with_reference", "reads_disagree_beside_the_site",
    "distinct_sites", "distinct_motifs", "supported_sites", "chemistry",
]


def site_of(path: str) -> tuple[dict, list[dict]]:
  """The flucut fields of one sample, prefixed fc_, and its readings."""
  with open(path) as f:
    kept = json.load(f)
  site = kept.get("cleavage_site") or {}
  row = {"fc_" + f: site.get(f, "") for f in SITE_FIELDS}
  row["fc_reads_written"] = kept.get("reads_written", "")
  row["fc_subtype"] = kept.get("subtype") or ""
  return row, site.get("sites", [])


def consensus_readings(conf: dict, ds) -> tuple[dict, list[str]]:
  """The rows of the consensus readings table of the dataset by sample,
  and the columns copied from it; empty where the dataset gives none."""
  try:
    path = ds.get("resources.consensus_readings")
  except DatasetError:
    return {}, []
  columns = conf["consensus_readings"]
  rows = read_tsv(path)
  key = columns["sample"]
  return {r[key]: r for r in rows}, list(columns["copy"])


def main() -> None:
  results = sys.argv[1]
  ds = run_files.dataset()
  conf = run_files.settings()
  readings, copy = consensus_readings(conf, ds)
  carried = run_files.sample_columns(ds)

  rows, found = [], []
  for sample in ds.samples:
    name = sample["sample"]
    path = os.path.join(results, "sites", name, "cleavage_site.json")
    if not os.path.exists(path):
      print(f"no cleavage site read: {name}")
      continue
    row = {"sample": name}
    row.update({c: sample.get(c, "") for c in carried})
    labels = readings.get(name)
    if readings and labels is None:
      print(f"not in the consensus readings: {name}")
    for column in copy:
      if column not in row or not row[column]:
        row[column] = (labels or {}).get(column, "")
    site, sites = site_of(path)
    row.update(site)
    rows.append(row)
    for rank, reading in enumerate(sites, start=1):
      found.append({"sample": name, "rank": rank, **reading})

  if not rows:
    sys.exit(f"no sample has a cleavage site in {results}/sites: "
             f"run the step flucut first")
  rows.sort(key=lambda r: r["sample"])
  found.sort(key=lambda r: (r["sample"], r["rank"]))
  write_tsv(os.path.join(results, run_files.SITES), rows)
  write_tsv(os.path.join(results, run_files.READINGS), found)


if __name__ == "__main__":
  main()
