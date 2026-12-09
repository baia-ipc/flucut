#!/usr/bin/env python3
# (c) 2026 Giorgio Gonnella
"""The internal priming sites and the depth of several datasets together.

  pool_priming.py <out-dir> <results-dir> [<results-dir> ...]

Each <results-dir> is the results directory of a dataset with
priming_sites.tsv and priming_depth.tsv (priming_sites.py). Writes to
<out-dir>:

  priming_recurrent_sites.tsv  the sites of all samples: positions on the
                               same segment and end at most MERGE_DISTANCE
                               apart are one site (whatever the reference and
                               the primer), named by the position with the
                               most reads; with the samples that carry it
                               (MIN_READS reads or more start there) and
                               their reads
  priming_depth.tsv            the rows of all the datasets
  priming_samples.tsv          the samples of the datasets (their number is
                               what a site is a share of)
"""

import os
import sys

import pandas as pd

MERGE_DISTANCE = 5     # sites of two samples this close are one site
MIN_READS = 10         # reads starting at a site for a sample to carry it


def cluster(sites):
  """Give the sites of all samples a common position."""
  keys = ["gene", "end"]
  sites = sites.sort_values(keys + ["position"]).copy()
  same = (sites[keys].shift() == sites[keys]).all(axis=1)
  near = sites.position.diff().le(MERGE_DISTANCE)
  sites["cluster"] = (~(same & near)).cumsum()
  top = sites.loc[sites.groupby("cluster").reads.idxmax(),
                  ["cluster", "position"]]
  sites["site_position"] = sites.cluster.map(dict(zip(top.cluster,
                                                      top.position)))
  return sites.drop(columns="cluster")


def recurrent(sites):
  keys = ["gene", "end", "site_position"]
  per_sample = sites.groupby(keys + ["sample_id"], as_index=False).reads.sum()
  table = per_sample.groupby(keys).agg(
      samples=("sample_id", "nunique"), reads=("reads", "sum")).reset_index()
  return table.sort_values("reads", ascending=False)


def main(out, results):
  sites, depth, samples = [], [], []
  for directory in results:
    sites.append(pd.read_csv(os.path.join(directory, "priming_sites.tsv"),
                             sep="\t", keep_default_na=False))
    depth.append(pd.read_csv(os.path.join(directory, "priming_depth.tsv"),
                             sep="\t", keep_default_na=False))
    samples.append(pd.read_csv(os.path.join(directory, "priming_depth.tsv"),
                               sep="\t", usecols=["sample_id"],
                               keep_default_na=False).drop_duplicates())
  os.makedirs(out, exist_ok=True)
  sites = pd.concat(sites)
  recurrent(cluster(sites[sites.reads >= MIN_READS])).to_csv(
      os.path.join(out, "priming_recurrent_sites.tsv"), sep="\t",
      index=False)
  pd.concat(depth).to_csv(os.path.join(out, "priming_depth.tsv"), sep="\t",
                          index=False)
  pd.concat(samples).to_csv(os.path.join(out, "priming_samples.tsv"),
                            sep="\t", index=False)


if __name__ == "__main__":
  if len(sys.argv) < 3:
    sys.exit(__doc__)
  main(sys.argv[1], sys.argv[2:])
