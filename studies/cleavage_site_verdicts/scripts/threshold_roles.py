#!/usr/bin/env python3
"""Which part of the rule holds each sample back, and how the two
supports are distributed.

threshold_roles.tsv   the samples kept from a firm verdict by each of the
                      three thresholds alone, by more than one of them,
                      and by the reference condition alone. The three are
                      substitutes: a sample kept from firm by one is
                      often kept from firm by another as well, which is
                      why a fit can set one of them to zero without
                      losing anything.
support_by_group.tsv  the support at the site and in the control windows,
                      by chemistry and by whether the consensus reads the
                      site in one frame: how many samples lie below each
                      threshold, and the median, smallest and largest
                      support of the group.

Usage:
    threshold_roles.py <results dir>
"""

import os
import sys

import numpy as np

import rule
import run_files
from studylib.tables import read_tsv, write_tsv


def roles(samples: rule.Samples, thresholds) -> list[dict]:
  min_reads, min_support, min_control = thresholds
  few = samples.reads < min_reads
  weak_site = samples.support < min_support
  weak_control = ((samples.control_reads > 0)
                  & (samples.control < min_control))
  tripped = few.astype(int) + weak_site + weak_control
  not_firm = few | weak_site | weak_control | samples.disagrees
  rows = []
  for name, mask in (
      ("the read floor alone", few & ~weak_site & ~weak_control),
      ("the support floor alone", ~few & weak_site & ~weak_control),
      ("the control floor alone", ~few & ~weak_site & weak_control),
      ("more than one of them", not_firm & (tripped > 1)),
      ("the reference condition alone",
       samples.disagrees & (tripped == 0)),
      ("nothing: called firm", ~not_firm)):
    rows.append({"held_back_by": name, "samples": int(mask.sum()),
                 "frameshifted": int((mask & samples.frameshifted).sum())})
  return rows


def group_value(row: dict, field: str) -> str:
  return row.get(field, "") or row.get("fc_" + field, "") or "not recorded"


def support_by_group(samples: rule.Samples, thresholds) -> list[dict]:
  min_reads, min_support, min_control = thresholds
  chemistries = sorted({group_value(r, "chemistry")
                        for r in samples.rows})
  rows = []
  for chemistry in ["all"] + chemistries:
    in_chemistry = np.array([chemistry == "all"
                             or group_value(r, "chemistry") == chemistry
                             for r in samples.rows])
    for state, mask in (("all", in_chemistry),
                        ("consensus in one frame",
                         in_chemistry & ~samples.frameshifted),
                        ("consensus frameshifted",
                         in_chemistry & samples.frameshifted)):
      if not mask.any():
        continue
      site = samples.support[mask]
      control = samples.control[mask]
      ratio = np.divide(site, control, out=np.full(site.shape, np.nan),
                        where=control > 0)
      rows.append({
          "chemistry": chemistry, "consensus": state,
          "samples": int(mask.sum()),
          "below_the_read_floor": int((samples.reads[mask]
                                       < min_reads).sum()),
          "below_the_support_floor": int((site < min_support).sum()),
          "below_the_control_floor": int((control < min_control).sum()),
          "support_at_the_site_median": float(np.median(site)),
          "support_at_the_site_min": float(site.min()),
          "support_at_the_site_max": float(site.max()),
          "control_support_median": float(np.median(control)),
          "control_support_min": float(control.min()),
          "control_support_max": float(control.max()),
          "site_over_control_median": float(np.nanmedian(ratio)),
      })
  return rows


def main() -> None:
  results = sys.argv[1]
  conf = run_files.settings()
  columns = conf["consensus_readings"]
  samples = rule.Samples(read_tsv(os.path.join(results,
                                               run_files.SITES)),
                         columns["frameshift"], columns["extra_bases"])
  thresholds = run_files.thresholds(conf)
  rows = roles(samples, thresholds)
  write_tsv(os.path.join(results, "threshold_roles.tsv"), rows)
  write_tsv(os.path.join(results, "support_by_group.tsv"),
            support_by_group(samples, thresholds))
  by_name = {r["held_back_by"]: r for r in rows}
  alone = by_name["the support floor alone"]
  print(f"kept from firm by the support floor alone: {alone['samples']} "
        f"samples, {alone['frameshifted']} of them with a frameshifted "
        f"consensus")


if __name__ == "__main__":
  main()
