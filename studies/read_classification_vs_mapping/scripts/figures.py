#!/usr/bin/env python3
"""
Figures of the agreement between flucut and the mapping.

Usage:
    figures.py <results_dir>

Reads sample_measures.tsv and internal_sites.tsv; writes, as PDF and
PNG under <results_dir>/figures/:
  agreement_by_sample    the main measures, one dot per sample
  priming_site_reads     reads at each internal priming site, flucut
                         against the mapping
"""

import sys

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

from summaries import read_table

BLUE, ORANGE = "#257de0", "#f47230"
INK, GREY = "#222222", "#8a8a8a"
MIN_CASES = 20
# measure, title, what the share is of
PANELS = [
    ("same_origin", "End origin: same call",
     "ends called by both methods"),
    ("internal_5p_confirmed", "Internal 5′ calls confirmed",
     "5′ ends flucut calls internal"),
    ("internal_5p_found", "Internal 5′ ends found",
     "5′ ends internal in the mapping"),
    ("terminal_5p_found", "Terminal 5′ ends found",
     "5′ ends terminal in the mapping"),
    ("same_read_origin", "Read class: same origin",
     "amplicons compared"),
    ("deletion_class_confirmed", "Deletion calls confirmed",
     "amplicons flucut calls deletion"),
    ("deletion_class_found", "Deletion amplicons found",
     "amplicons with a deletion in the mapping"),
    ("depth_difference", "Coverage: difference per position",
     "measured depth, all segments"),
]


def save(figure, out: str, name: str) -> None:
    # no creation date, so that two runs write the same files
    figure.savefig(f"{out}/figures/{name}.pdf", dpi=200, bbox_inches="tight",
                   metadata={"CreationDate": None})
    figure.savefig(f"{out}/figures/{name}.png", dpi=200, bbox_inches="tight")
    plt.close(figure)


def strip(axis, table, measure: str, title: str, of: str) -> None:
    rows = table.dropna(subset=[measure])
    if measure + "_of" in rows:
        rows = rows[rows[measure + "_of"] >= MIN_CASES]
    values = rows[measure] * 100
    shown = values.clip(upper=np.percentile(values, 99) * 1.5 + 1e-9) \
        if measure == "depth_difference" else values
    jitter = np.random.default_rng(1).uniform(-0.3, 0.3, len(values))
    axis.scatter(shown, jitter, s=14, color=BLUE, alpha=0.6, linewidths=0)
    median = values.median()
    axis.axvline(median, color=INK, linewidth=1)
    worst = values.idxmax() if measure == "depth_difference" \
        else values.idxmin()
    left = shown[worst] < (shown.min() + shown.max()) / 2
    axis.annotate(f"{rows.loc[worst, 'sample']}: {values[worst]:.4g}%",
                  (shown[worst], jitter[rows.index.get_loc(worst)]),
                  xytext=(-4 if left else 4, 24), textcoords="offset points",
                  arrowprops={"arrowstyle": "-", "color": GREY,
                              "linewidth": 0.6},
                  ha="left" if left else "right", fontsize=6.5, color=INK)
    axis.set_title(f"{title}\nmedian {median:.4g}% (n = {len(values)})",
                   fontsize=8, loc="left", color=INK)
    beyond = " (labelled sample beyond the axis)" \
        if shown[worst] < values[worst] else ""
    axis.set_xlabel(f"% of {of}{beyond}", fontsize=7, color=INK)
    axis.set_ylim(-0.6, 1.5)
    axis.set_yticks([])
    axis.tick_params(labelsize=7, colors=INK)
    for side in ("left", "right", "top"):
        axis.spines[side].set_visible(False)
    axis.spines["bottom"].set_color(GREY)


def agreement_by_sample(table, out: str) -> None:
    figure, axes = plt.subplots(4, 2, figsize=(7.2, 7.4))
    for axis, panel in zip(axes.ravel(), PANELS):
        strip(axis, table, *panel)
    figure.tight_layout(h_pad=1.6)
    save(figure, out, "agreement_by_sample")


def priming_site_reads(sites, out: str) -> None:
    figure, axis = plt.subplots(figsize=(4.6, 4.6))
    limit = sites[["reads_mapping", "reads_flucut"]].max().max() * 1.5
    axis.plot([0.7, limit], [0.7, limit], color=GREY, linewidth=1, zorder=1)
    for end, colour in (("5'", BLUE), ("3'", ORANGE)):
        part = sites[sites.end == end]
        axis.scatter(part.reads_mapping, part.reads_flucut.clip(lower=0.7),
                     s=7, color=colour, alpha=0.35, linewidths=0,
                     label=f"{end.replace(chr(39), '′')} end "
                           f"({len(part):,} sites)")
    axis.set_xscale("log")
    axis.set_yscale("log")
    axis.set_xlim(8, limit)
    axis.set_ylim(0.5, limit)
    axis.set_xlabel("reads at the site, mapping", fontsize=8, color=INK)
    axis.set_ylabel("reads at the site, flucut (bottom row: none)",
                    fontsize=8, color=INK)
    axis.tick_params(labelsize=7, colors=INK)
    axis.legend(fontsize=7, frameon=False, loc="upper left")
    for side in ("right", "top"):
        axis.spines[side].set_visible(False)
    save(figure, out, "priming_site_reads")


def main(out: str) -> None:
    agreement_by_sample(read_table(f"{out}/sample_measures.tsv"), out)
    sites = read_table(f"{out}/internal_sites.tsv")
    priming_site_reads(sites[sites.reads_mapping >= 10], out)
    print(f"figures written to {out}/figures")


if __name__ == "__main__":
    if len(sys.argv) != 2:
        sys.exit(__doc__)
    main(sys.argv[1])
