#!/usr/bin/env python3
# (c) 2026 Giorgio Gonnella
"""What the run that only cuts the deletion reads changes, of several
datasets together.

  pool_deletions.py <out-dir> <results-dir> [<results-dir> ...]

Each <results-dir> is the results directory of a dataset with the tables of
the counts step (count_events.py, count_residues.py, common_positions.py),
error_positions.tsv (the errors step) and deletion_depth.tsv. Writes to
<out-dir>, each the rows of all datasets:

  deletion_samples.tsv           the samples (their number is what a count is
                                 a share of) and their changed positions
  deletion_depth.tsv             the mean depth of each sample's segments and
                                 the share from reads with an internal
                                 deletion
  deletions_positions.tsv        the changed positions, one by one
  deletions_sites.tsv            the sites that samples change (positions
                                 within MERGE_DISTANCE are one site), most
                                 samples first, with the samples split by
                                 effect on the protein
  deletions_error_positions.tsv  the changed positions by the error they
                                 belong to (error_types.py)
  deletions_regions.tsv          the deleted regions (runs of 10 or more
                                 bases that one consensus lacks)
  deletions_markers.tsv          each marker by what the two consensus
                                 sequences read
"""

import os
import sys

import pandas as pd

from common_positions import common_sites

MERGE_DISTANCE = 5     # positions this close are one site


def pooled(results, name, **options):
  """The rows of <name> in the results directory of every dataset."""
  parts = [pd.read_csv(os.path.join(d, name), sep="\t",
                       keep_default_na=False, **options) for d in results]
  return pd.concat(parts, ignore_index=True)


def regions(results):
  """The events of kind `deleted region` of every dataset."""
  events = pooled(results, "indel_events.tsv")
  return events[events.kind == "deleted region"]


def write(table, out, name):
  table.to_csv(os.path.join(out, name), sep="\t", index=False)


def main():
  out, results = sys.argv[1], sys.argv[2:]
  os.makedirs(out, exist_ok=True)
  write(pooled(results, "deletions_by_sample.tsv")[["sample_id", "positions"]],
        out, "deletion_samples.tsv")
  write(pooled(results, "deletion_depth.tsv"), out, "deletion_depth.tsv")
  positions = pooled(results, "deletions_positions.tsv")
  write(positions, out, "deletions_positions.tsv")
  placed = positions[positions.position != ""].astype({"position": int})
  write(common_sites(placed, MERGE_DISTANCE, 1), out, "deletions_sites.tsv")
  write(pooled(results, "error_positions.tsv"), out,
        "deletions_error_positions.tsv")
  write(regions(results), out, "deletions_regions.tsv")
  write(pooled(results, "deletions_markers.tsv"), out,
        "deletions_markers.tsv")
  print(f"{len(positions)} positions of "
        f"{pooled(results, 'deletions_by_sample.tsv').shape[0]} samples")


if __name__ == "__main__":
  main()
