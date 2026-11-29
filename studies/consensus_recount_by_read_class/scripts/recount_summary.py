#!/usr/bin/env python3
"""The summaries of the consensus recount: how many changes survive
without the primer-proximal deletion reads, and how often the deletion
reads carry the alleles and haplotypes of the full templates.

Reads consensus_recount.tsv and haplotype_pairs.tsv of recount_reads.py
in --out and writes there consensus_recount_summary.tsv (the outcomes by
kind of change, at each proximal distance) and read_class_summary.tsv
(positions and position pairs where the majority allele, or the main
haplotype, of each class of deletion reads is that of the full
templates; the median share of each class carrying A's base). A class
is compared at a position only with at least MIN_CLASS_READS reads.
"""
import argparse
import os

import numpy as np
import pandas as pd

MIN_CLASS_READS = 20


def summarise(pos: pd.DataFrame, pairs: pd.DataFrame, dists: list[int],
              main_d: int) -> tuple[pd.DataFrame, pd.DataFrame]:
  rows = []
  pos = pos.assign(group=np.where(pos["class"] == "base_changed",
                                  "changed base, " + pos["kind"],
                                  "changed mixed-base call"))
  for d in dists:
    for grp, g in pos.groupby("group"):
      vc = g[f"outcome_{d}"].value_counts()
      rows.append({"proximal_distance": d, "change": grp,
                   "positions": len(g),
                   **{k: int(vc.get(k, 0)) for k in (
                       "survives", "undone", "other call",
                       "recount differs from A",
                       "indel, not recounted")},
                   "median_share_of_deletion_reads_proximal": round(
                       float((g[f"proximal_deletion_reads_{d}"]
                              / g["deletion_reads"].replace(0, np.nan))
                             .median()), 4)})
  summ = pd.DataFrame(rows)
  rc = []
  ok = pos[(pos["full_reads"] >= MIN_CLASS_READS) &
           (pos["deletion_reads"] >= MIN_CLASS_READS) &
           (pos["kind"] != "indel")]
  for grp, g in [("all", ok)] + list(ok.groupby("group")):
    rc.append({"what": "positions, majority of deletion reads = majority "
               "of full templates", "set": grp, "n": len(g),
               "same": int((g["deletion_majority"]
                            == g["full_majority"]).sum())})
    for label in ("deletion_distal", "deletion_proximal"):
      h = g[g[f"{label}_reads"] >= MIN_CLASS_READS]
      rc.append({"what": f"positions, majority of {label.replace('_', ' ')}"
                 " reads = majority of full templates", "set": grp,
                 "n": len(h), "same": int((h[f"{label}_majority"]
                                           == h["full_majority"]).sum())})
  if len(pairs):
    for label in ("deletion", "deletion_distal", "deletion_proximal"):
      h = pairs[(pairs["full_reads"] >= MIN_CLASS_READS) &
                (pairs[f"{label}_reads"] >= MIN_CLASS_READS)]
      rc.append({"what": "position pairs, main haplotype of "
                 f"{label.replace('_', ' ')} reads = main haplotype of "
                 "full templates", "set": "all", "n": len(h),
                 "same": int((h[f"{label}_top"] == h["full_top"]).sum())})
  rcdf = pd.DataFrame(rc)
  rcdf["share"] = (rcdf["same"] / rcdf["n"].replace(0, np.nan)).round(4)
  # share of the reads of each class carrying A's base, at the positions
  # where A calls one base (substitutions; ambiguity codes appearing in B)
  # and each class has enough reads; median over the positions
  med = []
  for kind in ("substitution", "ambiguity_appeared"):
    g = pos[(pos["kind"] == kind) &
            (pos["full_reads"] >= MIN_CLASS_READS) &
            (pos["deletion_distal_reads"] >= MIN_CLASS_READS) &
            (pos["deletion_proximal_reads"] >= MIN_CLASS_READS)]
    for label in ("full", "deletion_distal", "deletion_proximal"):
      v = pd.to_numeric(g[f"{label}_share_of_before"], errors="coerce")
      med.append({"what": f"median share of {label.replace('_', ' ')} "
                  "reads carrying the base of A", "set": kind,
                  "n": len(g), "same": np.nan,
                  "share": round(float(v.median()), 4)})
  rcdf = pd.concat([rcdf, pd.DataFrame(med)], ignore_index=True)
  rcdf["same"] = rcdf["same"].astype("Int64")
  return summ, rcdf


def main() -> None:
  p = argparse.ArgumentParser(description=__doc__,
                              formatter_class=argparse.RawTextHelpFormatter)
  p.add_argument("--proximal-distances", default="10,20,50")
  p.add_argument("--proximal-distance", type=int, default=20)
  p.add_argument("--out", required=True)
  a = p.parse_args()
  dists = sorted({int(x) for x in a.proximal_distances.split(",")}
                 | {a.proximal_distance})
  pos = pd.read_csv(os.path.join(a.out, "consensus_recount.tsv"), sep="\t",
                    keep_default_na=False, na_values=[""])
  path = os.path.join(a.out, "haplotype_pairs.tsv")
  pairs = pd.read_csv(path, sep="\t", keep_default_na=False,
                      na_values=[""]) if os.path.getsize(path) > 1 else \
      pd.DataFrame()
  summ, rc = summarise(pos, pairs, dists, a.proximal_distance)
  summ.to_csv(os.path.join(a.out, "consensus_recount_summary.tsv"),
              sep="\t", index=False)
  rc.to_csv(os.path.join(a.out, "read_class_summary.tsv"), sep="\t",
            index=False)
  print(summ.to_string(index=False))
  print(rc.to_string(index=False))


if __name__ == "__main__":
  main()
