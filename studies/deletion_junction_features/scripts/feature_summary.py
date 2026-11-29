#!/usr/bin/env python3
"""The three junction features against their nulls, and the summary.

Reads the junction table and the nulls written into --work by
build_junctions.py and junction_tables.py, and writes into --out:

  microhomology_distribution.tsv, proximity_distribution.tsv,
  recurrence_distribution.tsv  observed against null, for the junctions
                               with at least --table-min-reads reads and
                               those with at least 20
  feature_summary.tsv          counts and shares of the junctions and of
                               their nulls

The recurrence is also summarised without the samples that hold more
than one virus (column mixed_with of --samples), and the internal sites
of the mapping left out of the priming sites (more than
--site-max-mismatches mismatches) are counted with those that lie at a
breakpoint.
"""
import argparse
import os

import numpy as np
import pandas as pd

from junction_files import (NO_SITE, load, nearest, read_samples,
                            sharing_an_isolate)
from studylib.tables import read_frame

# the junctions with at least this many reads are also summarised apart
LARGE = 20


def distribution(obs: pd.Series, null: pd.Series, bins: list, labels: list,
                 name: str, set_name: str) -> pd.DataFrame:
  o = pd.cut(obs, bins=bins, labels=labels, right=True).value_counts()
  nl = pd.cut(null, bins=bins, labels=labels, right=True).value_counts()
  df = pd.DataFrame({name: labels})
  df.insert(0, "set", set_name)
  df["observed"] = [int(o.get(k, 0)) for k in labels]
  df["observed_share"] = (df["observed"] / max(len(obs), 1)).round(4)
  df["null"] = [int(nl.get(k, 0)) for k in labels]
  df["null_share"] = (df["null"] / max(len(null), 1)).round(4)
  return df


def main() -> None:
  p = argparse.ArgumentParser(description=__doc__,
                              formatter_class=argparse.RawTextHelpFormatter)
  p.add_argument("--samples", required=True)
  p.add_argument("--work", required=True)
  p.add_argument("--sites", required=True,
                 help="internal sites of the mapping, for the count of "
                      "the sites left out")
  p.add_argument("--site-min-reads", type=int, default=20)
  p.add_argument("--site-max-mismatches", type=int, default=5)
  p.add_argument("--recurrence-tolerance", type=int, default=2)
  p.add_argument("--recurrence-tolerances", default="0,2,5,10")
  p.add_argument("--recurrence-min-reads", type=int, default=3)
  p.add_argument("--table-min-reads", type=int, default=2)
  p.add_argument("--proximal-distance", type=int, default=20)
  p.add_argument("--out", required=True)
  a = p.parse_args()

  samples = read_samples(a.samples)
  j = read_frame(os.path.join(a.work, "junction_table.tsv.gz"))
  rec_null = read_frame(os.path.join(a.work, "recurrence_null.tsv.gz"))
  tols = sorted({int(t) for t in a.recurrence_tolerances.split(",")}
                | {a.recurrence_tolerance})
  elig_mask = j["reads"] >= a.recurrence_min_reads

  # distributions
  mh_null = load(a.work, "null_microhomology", samples)
  px_null = load(a.work, "null_proximity", samples)
  os_null = load(a.work, "null_other_sites", samples)
  mh_bins = [-1] + list(range(0, 10)) + [10**6]
  mh_labels = [str(i) for i in range(0, 10)] + ["10+"]
  d_bins = [-1, 5, 10, 20, 50, 100, 200, 500, NO_SITE - 1, NO_SITE]
  d_labels = ["0-5", "6-10", "11-20", "21-50", "51-100", "101-200",
              "201-500", ">500", "no site"]
  t_bins = [-10**6, 0, 20, 50, 100, 200, 300, 500, 10**6]
  t_labels = ["<=0", "1-20", "21-50", "51-100", "101-200", "201-300",
              "301-500", ">500"]
  px_null["site_distance"] = nearest(px_null, "left_site_distance",
                                     "right_site_distance")
  px_null["terminus_distance"] = np.minimum(
      px_null["left_terminus_distance"], px_null["right_terminus_distance"])
  mh_parts, px_parts = [], []
  for name, mn in ((f"junctions with >= {a.table_min_reads} reads",
                    a.table_min_reads),
                   (f"junctions with >= {LARGE} reads", LARGE)):
    keys = j.loc[j["reads"] >= mn, ["sample_id", "junction"]]
    obs = j[j["reads"] >= mn]
    mn_null = mh_null.merge(keys, on=["sample_id", "junction"])
    pn_null = px_null.merge(keys, on=["sample_id", "junction"])
    on_null = os_null.merge(keys, on=["sample_id", "junction"])
    mh_parts.append(distribution(obs["microhomology"],
                                 mn_null["microhomology"], mh_bins,
                                 mh_labels, "microhomology", name))
    d = distribution(obs["site_distance"], pn_null["site_distance"],
                     d_bins, d_labels, "distance", name)
    d.insert(1, "to", "nearest internal priming site of the sample")
    o = distribution(obs["site_distance"],
                     on_null["site_distance"].replace(-1, NO_SITE),
                     d_bins, d_labels, "distance", name)
    o.insert(1, "to", "nearest internal priming site; null: sites of "
             "another sample, breakpoints kept")
    t = distribution(obs["terminus_distance"],
                     pn_null["terminus_distance"], t_bins, t_labels,
                     "distance", name)
    t.insert(1, "to", "terminal primer")
    px_parts += [d, o, t]
  pd.concat(mh_parts).to_csv(
      os.path.join(a.out, "microhomology_distribution.tsv"), sep="\t",
      index=False)
  pd.concat(px_parts).to_csv(
      os.path.join(a.out, "proximity_distribution.tsv"), sep="\t",
      index=False)
  r_bins = [-1, 0, 1, 2, 5, 10, 10**6]
  r_labels = ["0", "1", "2", "3-5", "6-10", ">10"]
  obs_e = j[elig_mask]
  rec_parts = []
  for col, label in (("recurrence_runs", "other runs"),
                     ("recurrence_independent",
                      "other isolates in other runs"),
                     ("recurrence_same_run", "other samples of the same run")):
    d = distribution(obs_e[col], rec_null[col], r_bins, r_labels,
                     "count", f"junctions with >= {a.recurrence_min_reads}"
                     " reads")
    d.insert(1, "recurs_in", label)
    rec_parts.append(d)
  pd.concat(rec_parts).to_csv(
      os.path.join(a.out, "recurrence_distribution.tsv"), sep="\t",
      index=False)

  # summary
  s = []

  def add(item, value):
    s.append({"item": item, "value": value})

  add("samples", len(samples))
  add("deleted intervals (one per junction of an amplicon)",
      int(j["reads"].sum()))
  add("junctions", len(j))
  for mn in (a.table_min_reads, a.recurrence_min_reads, LARGE):
    sel = j["reads"] >= mn
    add(f"junctions with >= {mn} reads", int(sel.sum()))
    add(f"reads in junctions with >= {mn} reads",
        int(j.loc[sel, "reads"].sum()))
  for mn in (a.table_min_reads, LARGE):
    name = str(mn)
    obs = j[j["reads"] >= mn]
    keys = obs[["sample_id", "junction"]]
    mn_null = mh_null.merge(keys, on=["sample_id", "junction"])
    pn_null = px_null.merge(keys, on=["sample_id", "junction"])
    add(f"microhomology median, junctions >= {name} reads",
        float(obs["microhomology"].median()))
    add(f"microhomology median, null of >= {name}",
        float(mn_null["microhomology"].median()))
    for k in (2, 3, 5):
      add(f"share with microhomology >= {k}, junctions >= {name} reads",
          round(float((obs["microhomology"] >= k).mean()), 4))
      add(f"share with microhomology >= {k}, null of >= {name}",
          round(float((mn_null["microhomology"] >= k).mean()), 4))
    add(f"share primer-proximal ({a.proximal_distance} b), junctions >= "
        f"{name} reads", round(float(obs["primer_proximal"].mean()), 4))
    add(f"reads in primer-proximal junctions, junctions >= {name} reads",
        round(float(obs.loc[obs["primer_proximal"], "reads"].sum()
                    / obs["reads"].sum()), 4))
    null_prox = (pn_null["site_distance"] <= a.proximal_distance) | \
        (pn_null["terminus_distance"] <= a.proximal_distance)
    add(f"share primer-proximal ({a.proximal_distance} b), null of >= "
        f"{name}", round(float(null_prox.mean()), 4))
    add(f"share within {a.proximal_distance} b of an internal site, "
        f"junctions >= {name} reads",
        round(float((obs["site_distance"] <= a.proximal_distance).mean()),
              4))
    add(f"share within {a.proximal_distance} b of an internal site, "
        f"null of >= {name}",
        round(float((pn_null["site_distance"]
                     <= a.proximal_distance).mean()), 4))
    on_null = os_null.merge(keys, on=["sample_id", "junction"])
    add(f"share within {a.proximal_distance} b of an internal site, "
        f"null of sites of another sample, >= {name}",
        round(float(((on_null["site_distance"] >= 0) &
                     (on_null["site_distance"] <= a.proximal_distance))
                    .mean()), 4))
    add(f"share within {a.proximal_distance} b of a terminal primer, "
        f"junctions >= {name} reads",
        round(float((obs["terminus_distance"]
                     <= a.proximal_distance).mean()), 4))
  # samples holding more than one virus: the recurrence also without them
  excl = set(samples.loc[samples["mixed_with"] != "", "sample_id"])
  for label, sel in (("", obs_e.index),
                     (" (without " + ", ".join(sorted(excl)) + ")",
                      obs_e.index[~obs_e["sample_id"].isin(excl)])):
    if not label or excl:
      e = j.loc[sel]
      add(f"junctions in the recurrence counts{label}", len(e))
      for col in ("recurrence_samples", "recurrence_runs",
                  "recurrence_independent", "recurrence_same_run"):
        add(f"share with {col} >= 1{label}",
            round(float((e[col] >= 1).mean()), 4))
        add(f"reads in junctions with {col} >= 1{label}",
            round(float(e.loc[e[col] >= 1, "reads"].sum()
                        / e["reads"].sum()), 4))
  for col in ("recurrence_runs", "recurrence_independent",
              "recurrence_same_run"):
    add(f"share with {col} >= 1, null",
        round(float((rec_null[col] >= 1).mean()), 4))
  for t in tols:
    if t != a.recurrence_tolerance:
      add(f"share with recurrence_runs >= 1 at tolerance {t}",
          round(float((obs_e[f"recurrence_runs_t{t}"] >= 1).mean()), 4))
  # sites left out of the priming sites: where are they?
  st = read_frame(a.sites)
  mm = pd.to_numeric(st["primer_template_mismatches"], errors="coerce")
  st = st[st["reads_mapping"] >= a.site_min_reads]
  far = st[mm.loc[st.index] > a.site_max_mismatches]
  big = j[j["reads"] >= LARGE]
  bp = {k: np.sort(np.concatenate([g["left_breakpoint"].to_numpy(),
                                   g["right_breakpoint"].to_numpy()]))
        for k, g in big.groupby(["sample_id", "reference"])}
  near = 0
  for r in far.itertuples():
    arr = bp.get((r.sample_id, r.reference))
    if arr is not None and arr.size:
      i = np.searchsorted(arr, r.position)
      d = min(abs(int(arr[k]) - r.position) for k in (i - 1, i)
              if 0 <= k < arr.size)
      near += d <= a.proximal_distance
  add(f"sites of the mapping with >= {a.site_min_reads} reads", len(st))
  add(f"of them with more than {a.site_max_mismatches} primer mismatches "
      "(left out)", len(far))
  add(f"left-out sites within {a.proximal_distance} b of a breakpoint of "
      f"a junction with >= {LARGE} reads of the sample", int(near))
  add("reads at the left-out sites", int(far["reads_mapping"].sum()))
  same = obs_e[obs_e["sample_id"].isin(sharing_an_isolate(samples))]
  add("junctions of isolates with several libraries", len(same))
  add("of them found in another library of the same isolate",
      int((same["recurrence_same_isolate"] >= 1).sum()))
  pd.DataFrame(s).to_csv(os.path.join(a.out, "feature_summary.tsv"),
                         sep="\t", index=False)
  print(pd.DataFrame(s).to_string(index=False))


if __name__ == "__main__":
  main()
