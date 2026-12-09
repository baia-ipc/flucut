#!/usr/bin/env python3
"""
Figures of the per-site agreement.

  site_agreement   every internal priming site with 50 ends or more:
                   (A) reads flucut counts there over those of the
                   mapping, as a cumulative distribution; (B) of the
                   mapping's ends at the site, the share flucut calls
                   internal at the same place, against the site's size

Usage:
    figures_precision.py <results_dir>
"""

import sys

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

from figures import BLUE, GREY, INK, ORANGE, save
from site_distribution import FAR_LABEL, NEAR, NEAR_LABEL
from studylib.tables import read_frame

def style(axis) -> None:
  axis.tick_params(labelsize=7, colors=INK)
  for side in ("right", "top"):
    axis.spines[side].set_visible(False)
  for side in ("left", "bottom"):
    axis.spines[side].set_color(GREY)


def site_panels(left, right, results: str, letters: str = "AB") -> None:
  sites = read_frame(f"{results}/sites/sites_read_by_read.tsv",
                     empty_is_missing=True)
  listed = read_frame(f"{results}/sites/listed_sites.tsv",
                      empty_is_missing=True)

  # (A) the measure of site_agreement.tsv, by distance class
  big = listed[listed.reads_mapping >= 50]
  empty = []
  for name, colour in ((FAR_LABEL, BLUE), (NEAR_LABEL, ORANGE)):
    part = big[big.place == name]
    if not len(part):
      empty.append(name)
      continue
    ratio = np.sort((part.reads_flucut / part.reads_mapping).clip(
        1e-3, 10))
    y = np.arange(1, len(ratio) + 1) / len(ratio) * 100
    left.step(ratio, y, where="post", color=colour, linewidth=1.3,
              label=f"{name} ({len(part):,} sites)")
  for x in (0.1, 0.5, 0.8, 1.2, 2):
    left.axvline(x, color=GREY, linewidth=0.5, linestyle=":")
  left.set_xscale("log")
  left.set_xlabel("reads at the site, flucut over the mapping",
                  fontsize=7, color=INK)
  left.set_ylabel("% of sites (50 reads or more)", fontsize=7, color=INK)
  left.set_title(f"{letters[0]}  Reads counted at each site", fontsize=8,
                 loc="left", color=INK)
  left.legend(fontsize=6.5, frameon=False, loc=(0.06, 0.5),
              title="; ".join(f"no site {n}" for n in empty) or None,
              title_fontsize=6.5, alignment="left")
  style(left)

  # (B) read by read
  big = sites[sites.ends_mapping >= 50]
  for name, colour, part in (
          (FAR_LABEL, BLUE, big[big.mapping_distance > NEAR]),
          (NEAR_LABEL, ORANGE, big[big.mapping_distance <= NEAR])):
    if not len(part):
      continue
    right.scatter(part.ends_mapping, part.found_share * 100, s=6,
                  color=colour, alpha=0.4, linewidths=0,
                  label=f"{name} ({len(part):,} sites)")
  right.set_xscale("log")
  right.set_xlabel("ends at the site, mapping", fontsize=7, color=INK)
  right.set_ylabel("% of them flucut calls internal there", fontsize=7,
                   color=INK)
  right.set_title(f"{letters[1]}  Ends found at each site", fontsize=8,
                  loc="left", color=INK)
  right.legend(fontsize=6.5, frameon=False, loc="center right",
               title="; ".join(f"no site {n}" for n in empty) or None,
               title_fontsize=6.5, alignment="left")
  style(right)


def site_agreement(results: str) -> None:
  figure, (left, right) = plt.subplots(1, 2, figsize=(7.2, 3.4))
  site_panels(left, right, results)
  figure.tight_layout()
  save(figure, results, "site_agreement")


def main(results: str) -> None:
  site_agreement(results)
  print(f"figures written to {results}/figures")


if __name__ == "__main__":
  if len(sys.argv) != 2:
    sys.exit(__doc__)
  main(sys.argv[1])
