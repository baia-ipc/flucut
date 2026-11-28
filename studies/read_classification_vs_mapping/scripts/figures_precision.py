#!/usr/bin/env python3
"""
Figures of the window sweep and of the per-site distribution.

  window_sweep     recall and precision of the end calls against the
                   terminal window (both methods at the same window, and
                   flucut as run against the mapping at that window),
                   with the run-bootstrap interval
  end_and_site_agreement  both, in one figure (A-D the sweep, E-F the
                   sites)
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
from summaries import read_table

FLUCUT_DEFAULT = (46, 59)   # template bases reached by --terminal-window 60
PANELS = [("5'", "internal_recall", "Internal 5′ ends found (recall)"),
          ("5'", "internal_precision", "Internal 5′ calls confirmed "
                                       "(precision)"),
          ("5'", "terminal_recall", "Terminal 5′ ends found (recall)"),
          ("3'", "internal_recall", "Internal 3′ ends found (recall)")]
SETTINGS = (("both at w", BLUE, "both methods at window w"),
            ("flucut as run", ORANGE, "flucut as run, mapping at w"))


def style(axis) -> None:
    axis.tick_params(labelsize=7, colors=INK)
    for side in ("right", "top"):
        axis.spines[side].set_visible(False)
    for side in ("left", "bottom"):
        axis.spines[side].set_color(GREY)


def sweep_panels(axes, sweep, letters: str = "") -> None:
    for i, (axis, (end, measure, title)) in enumerate(zip(axes, PANELS)):
        title = f"{letters[i]}  {title}" if letters else title
        axis.axvspan(*FLUCUT_DEFAULT, color=GREY, alpha=0.15, linewidth=0)
        axis.axvline(10, color=GREY, linewidth=0.8, linestyle=":")
        for setting, colour, label in SETTINGS:
            rows = sweep[(sweep.setting == setting) & (sweep.end == end)
                         & (sweep.measure == measure)]
            axis.fill_between(rows.window, rows.run_bootstrap_low * 100,
                              rows.run_bootstrap_high * 100, color=colour,
                              alpha=0.15, linewidth=0)
            axis.plot(rows.window, rows.value * 100, color=colour,
                      linewidth=1.4, label=label + " (pooled)")
            axis.plot(rows.window, rows["median"] * 100, color=colour,
                      linewidth=0.9, linestyle="--",
                      label=label + " (median of samples)")
        axis.set_title(title, fontsize=8, loc="left", color=INK)
        axis.set_xlabel("terminal window w (template bases from the "
                        "terminus)", fontsize=7, color=INK)
        axis.set_ylabel("%", fontsize=7, color=INK)
        axis.set_xlim(10, 60)
        style(axis)
    axes[0].annotate("mapping's window", (10.5, axes[0].get_ylim()[0]),
                     fontsize=6, color=GREY, va="bottom")
    axes[0].annotate("flucut's default", (FLUCUT_DEFAULT[0] + 0.5,
                                         axes[0].get_ylim()[0]),
                     fontsize=6, color=GREY, va="bottom")


def window_sweep(results: str) -> None:
    sweep = read_table(f"{results}/window_sweep/sweep.tsv")
    figure, axes = plt.subplots(2, 2, figsize=(7.2, 5.6))
    sweep_panels(axes.ravel(), sweep)
    handles, labels = axes[0, 0].get_legend_handles_labels()
    figure.legend(handles, labels, loc="lower center", ncol=2, fontsize=6.5,
                  frameon=False, bbox_to_anchor=(0.5, -0.04))
    figure.tight_layout(rect=(0, 0.06, 1, 1))
    save(figure, results, "window_sweep")


def site_panels(left, right, results: str, letters: str = "AB") -> None:
    sites = read_table(f"{results}/sites/sites_read_by_read.tsv")
    listed = read_table(f"{results}/sites/listed_sites.tsv")

    # (A) the measure of site_agreement.tsv, by distance class
    big = listed[listed.reads_mapping >= 50]
    for name, colour in (("beyond 60 bases", BLUE),
                         ("within 60 bases of the terminus", ORANGE)):
        part = big[big.place == name]
        ratio = np.sort((part.reads_flucut / part.reads_mapping).clip(
            1e-3, 10))
        y = np.arange(1, len(ratio) + 1) / len(ratio) * 100
        left.step(ratio, y, where="post", color=colour, linewidth=1.3,
                  label=f"{name} ({len(part):,} sites)")
    for x in (0.1, 0.5, 0.8, 1.2, 2):
        left.axvline(x, color=GREY, linewidth=0.5, linestyle=":")
    left.set_xscale("log")
    left.annotate("none", (1e-3, 50), xytext=(3, 0), textcoords="offset points",
                  fontsize=6, color=GREY, rotation=90, va="center")
    left.set_xlabel("reads at the site, flucut over the mapping",
                    fontsize=7, color=INK)
    left.set_ylabel("% of sites (50 reads or more)", fontsize=7, color=INK)
    left.set_title(f"{letters[0]}  Reads counted at each site", fontsize=8, loc="left",
                   color=INK)
    left.legend(fontsize=6.5, frameon=False, loc=(0.06, 0.5))
    style(left)

    # (B) read by read
    big = sites[sites.ends_mapping >= 50]
    for name, colour, part in (
            ("beyond 60 bases", BLUE, big[big.mapping_distance > 60]),
            ("within 60 bases", ORANGE, big[big.mapping_distance <= 60])):
        right.scatter(part.ends_mapping, part.found_share * 100, s=6,
                      color=colour, alpha=0.4, linewidths=0,
                      label=f"{name} ({len(part):,} sites)")
    right.set_xscale("log")
    right.set_xlabel("ends at the site, mapping", fontsize=7, color=INK)
    right.set_ylabel("% of them flucut calls internal there", fontsize=7,
                     color=INK)
    right.set_title(f"{letters[1]}  Ends found at each site", fontsize=8, loc="left",
                    color=INK)
    right.legend(fontsize=6.5, frameon=False, loc="center right")
    style(right)


def site_agreement(results: str) -> None:
    figure, (left, right) = plt.subplots(1, 2, figsize=(7.2, 3.4))
    site_panels(left, right, results)
    figure.tight_layout()
    save(figure, results, "site_agreement")


def disagreement(results: str) -> None:
    """Both figures in one, for the supplement: the sweep (A-D) and the
    sites (E, F)."""
    sweep = read_table(f"{results}/window_sweep/sweep.tsv")
    figure, axes = plt.subplots(3, 2, figsize=(7.2, 9.4))
    sweep_panels(axes[:2].ravel(), sweep, "ABCD")
    site_panels(axes[2, 0], axes[2, 1], results, "EF")
    handles, labels = axes[0, 0].get_legend_handles_labels()
    figure.legend(handles, labels, loc="upper center", ncol=2, fontsize=6.5,
                  frameon=False, bbox_to_anchor=(0.5, 0.355))
    figure.tight_layout(h_pad=4.2)
    save(figure, results, "end_and_site_agreement")


def main(results: str) -> None:
    window_sweep(results)
    site_agreement(results)
    disagreement(results)
    print(f"figures written to {results}/figures")


if __name__ == "__main__":
    if len(sys.argv) != 2:
        sys.exit(__doc__)
    main(sys.argv[1])
