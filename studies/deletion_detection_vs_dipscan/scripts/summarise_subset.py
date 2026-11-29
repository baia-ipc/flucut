#!/usr/bin/env python3
"""
Combine the tables of the samples of one subset, and summarise them by
simulated share of deletion reads and by deletion.

Usage:
  summarise_subset.py <samples.tsv> <subset> <deletions.tsv> <results>

Arguments:
  <samples.tsv>    The samples (work/samples.tsv of the evaluation).
  <subset>         The subset.
  <deletions.tsv>  Table of the simulated deletions, by genome.
  <results>        The results folder, with samples/<sample>/.

Writes to <results>/subsets/<subset>/: all_samples.tsv (one row per
sample compared, with its type of influenza), by_share.tsv (per simulated
share of deletion reads, over the genomes whose deletion is given on the
reference), the same for the influenza A and the influenza B genomes
alone (by_share_A.tsv, by_share_B.tsv) and by_deletion.tsv (per genome,
over the samples which contain its deletion).
"""

import os

import pandas as pd
from docopt import docopt

from group_counts import counts
from sample_summary import sample_summary
from truth import deletion_of


def by_deletion(table: pd.DataFrame) -> pd.DataFrame:
  rows = []
  keys = ["genome", "segment", "simulated_deletion", "deletion_length",
      "in_truth_table"]
  present = table[table["delvg_read_share"] > 0]
  for key, group in present.groupby(keys, sort=False):
    found = group[group["dipscan_detected"] == "yes"]
    seen = group[group["flucut_deletion_reads_at_junction"] >= 1]
    rows.append({
      **dict(zip(keys, key)), **counts(group),
      "dipscan_lowest_share_detected":
        found["delvg_read_share"].min() if len(found) else "",
      "flucut_lowest_share_with_reads":
        seen["delvg_read_share"].min() if len(seen) else "",
    })
  return pd.DataFrame(rows).sort_values("deletion_length")


def virus_of(subtype: str) -> str:
  """The type of influenza of a subtype (H1N1, H3N2, B/Victoria)."""
  return "B" if subtype.startswith("B") else "A"


def summarise_subset(samples_path: str, subset: str, deletions: str,
                     results: str) -> None:
  samples = pd.read_csv(samples_path, sep="\t", dtype=str,
                        keep_default_na=False)
  samples = samples[samples["subset"] == subset]
  out = os.path.join(results, "subsets", subset)
  os.makedirs(out, exist_ok=True)
  rows = []
  for _, row in samples.iterrows():
    tables = os.path.join(results, "samples", row["sample"])
    if not os.path.exists(os.path.join(tables, "segments.tsv")):
      continue  # not compared
    deletion = deletion_of(deletions, row["genome"])
    summary = sample_summary(row, deletion, tables)
    summary["in_truth_table"] = (
      "yes" if deletion.coordinates == "reference" else "no")
    summary["virus"] = virus_of(row["subtype"])
    rows.append(summary)
  if not rows:
    return
  table = pd.DataFrame(rows)
  table.to_csv(os.path.join(out, "all_samples.tsv"), sep="\t", index=False)
  in_range = table[table["in_truth_table"] == "yes"]
  for name, part in (("by_share.tsv", in_range),
                     ("by_share_A.tsv", in_range[in_range["virus"] == "A"]),
                     ("by_share_B.tsv", in_range[in_range["virus"] == "B"])):
    shares = [{"delvg_read_share": share, **counts(group)}
              for share, group in part.groupby("delvg_read_share")]
    pd.DataFrame(shares).to_csv(os.path.join(out, name), sep="\t",
                                index=False)
  by_deletion(table).to_csv(os.path.join(out, "by_deletion.tsv"),
                            sep="\t", index=False)


if __name__ == "__main__":
  args = docopt(__doc__, version="summarise_subset.py 1.0")
  summarise_subset(args["<samples.tsv>"], args["<subset>"],
                   args["<deletions.tsv>"], args["<results>"])
