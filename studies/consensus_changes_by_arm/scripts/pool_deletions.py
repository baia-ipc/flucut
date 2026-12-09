#!/usr/bin/env python3
# (c) 2026 Giorgio Gonnella
"""What the run that only cuts the deletion reads changes, of several
datasets together.

  pool_deletions.py <out-dir> <results-dir> [<results-dir> ...]

Each <results-dir> is the results directory of a dataset with the tables of
the counts step (count_events.py, count_residues.py), error_positions.tsv
(the errors step) and deletion_depth.tsv. Writes to <out-dir>, each the rows
of all datasets:

  deletion_samples.tsv           the samples (their number is what a count is
                                 a share of) and their changed positions
  deletion_depth.tsv             the mean depth of each sample's segments and
                                 the share from reads with an internal
                                 deletion
  deletions_positions.tsv        the changed positions, one by one, with the
                                 error each belongs to
  deletions_stretches.tsv        the stretches of changed positions of each
                                 sample (stretches.py)
  deletions_common_stretches.tsv the stretches of several samples that
                                 overlap, most samples first, with the
                                 samples split by effect on the protein
  deletions_regions.tsv          the deleted regions (runs of 10 or more
                                 bases that one consensus lacks)
  deletions_markers.tsv          each marker by what the two consensus
                                 sequences read
"""

import os
import sys

import pandas as pd

from stretches import GAP, common_stretches, stretches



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


def positions_with_errors(results):
  """The changed positions of every dataset, each with its error. The
  table of the errors has the rows of the changed positions in the same
  order, and no position."""
  positions = pooled(results, "deletions_positions.tsv")
  errors = pooled(results, "error_positions.tsv")
  same = ["sample_id", "segment", "gene", "class_name", "effect"]
  if len(positions) != len(errors) or not (
      positions[same].values == errors[same].values).all():
    sys.exit("deletions_positions.tsv and error_positions.tsv do not list "
             "the same positions")
  return positions.assign(error=errors["error"].values)


def main():
  out, results = sys.argv[1], sys.argv[2:]
  os.makedirs(out, exist_ok=True)
  write(pooled(results, "deletions_by_sample.tsv")[["sample_id", "positions"]],
        out, "deletion_samples.tsv")
  write(pooled(results, "deletion_depth.tsv"), out, "deletion_depth.tsv")
  positions = positions_with_errors(results)
  write(positions, out, "deletions_positions.tsv")
  placed = positions[positions.position != ""].astype({"position": int})
  found = stretches(placed, GAP)
  write(found, out, "deletions_stretches.tsv")
  write(common_stretches(found), out, "deletions_common_stretches.tsv")
  write(regions(results), out, "deletions_regions.tsv")
  write(pooled(results, "deletions_markers.tsv"), out,
        "deletions_markers.tsv")
  print(f"{len(positions)} positions in {len(found)} stretches of "
        f"{pooled(results, 'deletions_by_sample.tsv').shape[0]} samples")


if __name__ == "__main__":
  main()
