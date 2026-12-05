#!/usr/bin/env python3
"""
How closely the ends recomputed from the stored per-read tables
(end_calls.py) reproduce the counts of the mapping summaries
(end_origin_counts.tsv), at the windows the summaries were made with.

The ends are paired as the summaries pair them, so every compared end
must land in the same cell: the share that lands in another is given
per sample and pooled, and the script stops with an error if any does.
The stored calls are also checked
against the distances: every terminal or internal call of either method
must be the one its distance gives at its window
(end_calls/consistency.tsv).

Usage:
    check_end_calls.py <results_dir>

Writes end_calls/check.tsv.
"""

import sys

import pandas as pd

from end_call_tables import COMPARED, load_ends, sample_ids
from studylib.tables import read_frame

# the ends of the summaries not compared, by the name end_calls.py gives
# them
NOT_COMPARED = {"split differently": "split otherwise",
                "joined amplicon, not influenza": "split otherwise"}


def stored_counts(results: str) -> pd.DataFrame:
  table = read_frame(f"{results}/end_origin_counts.tsv", empty_is_missing=True)
  table["mapping"] = table.mapping.replace(NOT_COMPARED)
  table.loc[table.mapping.str.startswith("unmapped: "), "mapping"] = \
      "not influenza"
  return table.groupby(["sample_id", "end", "flucut", "mapping"],
                       as_index=False).ends.sum()


def main(results: str) -> None:
  stored = stored_counts(results)
  rows = []
  for sid in sample_ids():
    ends = load_ends(results, sid)
    mine = ends.groupby(["end", "flucut", "mapping"]).ends.sum()
    theirs = stored[stored.sample_id == sid].set_index(
        ["end", "flucut", "mapping"]).ends
    both = pd.concat([theirs.rename("stored"), mine.rename("mine")],
                     axis=1).fillna(0)
    compared = both[both.index.get_level_values("mapping").isin(
        COMPARED)]
    rows.append({"sample_id": sid,
                 "compared_stored": int(compared.stored.sum()),
                 "compared_recomputed": int(compared.mine.sum()),
                 "cells_moved": int((compared.mine - compared.stored)
                                    .abs().sum()),
                 "all_ends_stored": int(both.stored.sum()),
                 "all_ends_recomputed": int(both.mine.sum())})
  table = pd.DataFrame(rows)
  table["moved_share"] = (table.cells_moved
                          / table.compared_stored).round(6)
  consistency = read_frame(f"{results}/end_calls/consistency.tsv",
                           empty_is_missing=True)
  table = table.merge(consistency, on="sample_id")
  table.to_csv(f"{results}/end_calls/check.tsv", sep="\t",
               index=False)
  total = table.sum(numeric_only=True)
  print(f"ends in all: {total.all_ends_stored:.0f} stored, "
        f"{total.all_ends_recomputed:.0f} recomputed")
  print(f"compared ends: {total.compared_stored:.0f} stored, "
        f"{total.compared_recomputed:.0f} recomputed; "
        f"{total.cells_moved:.0f} in another cell "
        f"({total.cells_moved / total.compared_stored:.4%}); "
        f"largest share in a sample {table.moved_share.max():.4%}")
  for key in ("flucut_call_not_that_of_its_distance",
              "mapping_call_not_that_of_its_distance"):
    print(f"{key}: {table[key].sum()}")
  if total.cells_moved:
    sys.exit("the recomputed ends differ from those of the summaries")


if __name__ == "__main__":
  if len(sys.argv) != 2:
    sys.exit(__doc__)
  main(sys.argv[1])
