#!/usr/bin/env python3
"""
Compare subsets simulated from the same genomes with different numbers
of reads.

Usage:
  compare_subsets.py <outdir> <all_samples.tsv>...

Arguments:
  <outdir>           Folder of the tables written.
  <all_samples.tsv>  Table of all samples of a subset
                     (summarise_subset.py); the subset is named by the
                     folder of the table.

Writes by_share.tsv (per subset and simulated share of deletion reads,
over the genomes whose deletion is given on the reference: detection by
each tool, junction reads, position errors, DIPScan's proportion,
flucut's reads with a primer) and samples.tsv (one row per sample label,
the main columns of each subset side by side).
"""

import os

import pandas as pd
from docopt import docopt

from group_counts import counts

SIDE_BY_SIDE = [
  "read_pairs", "dipscan_detected", "dipscan_junction_reads",
  "dipscan_start_error", "dipscan_end_error", "dipscan_delvg_share",
  "dipscan_other_selected", "flucut_deletion_reads_at_junction",
  "flucut_deletion_reads_elsewhere", "flucut_deletion_share_of_depth",
  "flucut_gap_start_error", "flucut_gap_end_error",
  "flucut_reads_with_primer_share", "flucut_internal_share",
]
KEYS = ["label", "genome", "delvg_read_share", "segment",
    "simulated_deletion", "deletion_length", "in_truth_table"]


def compare_subsets(outdir: str, paths: list[str]) -> None:
  os.makedirs(outdir, exist_ok=True)
  shares, wide = [], None
  for path in paths:
    subset = os.path.basename(os.path.dirname(os.path.abspath(path)))
    table = pd.read_csv(path, sep="\t", keep_default_na=False,
                        dtype={"genome": str, "label": str})
    in_truth = table[table["in_truth_table"] == "yes"]
    for share, group in in_truth.groupby("delvg_read_share"):
      shares.append({"delvg_read_share": share, "subset": subset,
             **counts(group)})
    part = table[KEYS + SIDE_BY_SIDE].rename(
      columns={c: f"{c}_{subset}" for c in SIDE_BY_SIDE})
    wide = part if wide is None else wide.merge(part, on=KEYS)
  (pd.DataFrame(shares).sort_values(["delvg_read_share", "subset"])
  .to_csv(os.path.join(outdir, "by_share.tsv"), sep="\t", index=False))
  wide.sort_values("label").to_csv(os.path.join(outdir, "samples.tsv"),
                                   sep="\t", index=False)


if __name__ == "__main__":
  args = docopt(__doc__, version="compare_subsets.py 1.0")
  compare_subsets(args["<outdir>"], args["<all_samples.tsv>"])
