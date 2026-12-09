"""Figures of the report about the deletion itself: detected or not,
where, and in what share. Each function draws one figure over the
simulated datasets given ({name: table of all samples}), saves it as PDF
and PNG and returns the PNG path."""

import numpy as np

from report_data import genome_order, number
from style import (BAD, DIPSCAN, FLUCUT, INK, MUTED, TRUTH, plt, ramp,
         save_figure)


def _tiles(ax, table, genomes, column, colour, title, mark=None, extra=None):
  """Genomes by simulated share; the cell shows <column> (grey: the
    sample is not compared yet). <mark>: a
    yes/no column framed when yes; <extra>: a column whose non-empty,
    non-zero cells get a red dot."""
  shares = [s / 10 for s in range(10)]

  def grid(col):
    return (table.pivot(index="genome", columns="delvg_read_share",
              values=col)
        .reindex(index=genomes["genome"], columns=shares))

  values = grid(column)
  top = np.nanmax(values.to_numpy(dtype=float))
  ax.set_facecolor("#ecebe7")  # samples not compared yet
  ax.imshow(np.log10(values.to_numpy(dtype=float) + 1), cmap=ramp(colour),
       vmin=0, vmax=max(np.log10(top + 1), 2) * 1.25, aspect="auto")
  marks = grid(mark) if mark else None
  extras = grid(extra) if extra else None
  for i in range(len(values)):
    for j in range(len(shares)):
      if values.iloc[i, j] != values.iloc[i, j]:
        continue
      value = int(values.iloc[i, j])
      dark = value >= 300
      ax.text(j, i, f"{value:,}", ha="center", va="center", fontsize=5.5,
          color="white" if dark else INK)
      if marks is not None and marks.iloc[i, j] == "yes":
        ax.add_patch(plt.Rectangle((j - 0.46, i - 0.45), 0.92, 0.9,
                     fill=False, lw=1.5, ec=INK))
      if extras is not None and extras.iloc[i, j] not in ("", 0):
        ax.plot(j + 0.36, i - 0.3, "o", ms=4, color=BAD)
  ax.axvline(0.5, color=MUTED, lw=0.8)
  ax.set_xticks(range(len(shares)), [f"{100 * s:.0f}" for s in shares])
  ax.set_yticks(range(len(values)), genomes["label"], fontsize=6)
  ax.set_title(title, fontsize=7, loc="left")
  ax.grid(False)
  ax.tick_params(length=0)
  for spine in ax.spines.values():
    spine.set_visible(False)


def detection(datasets, folder):
  """Reads with the junction of the simulated deletion, per genome and
    simulated share, for each tool (framed where DIPScan selects the
    deletion; a red dot where it selects a breakpoint that was not
    simulated), and flucut's deletion reads which are not at that
    junction."""
  # one tool above the other, so that the figure keeps its type size
  # when it is printed at the width of a page
  fig, axes = plt.subplots(3 * len(datasets), 1, squeeze=False,
              figsize=(6.5, 3.0 * 3 * len(datasets)))
  for k, (name, table) in enumerate(datasets.items()):
    rows = axes[3 * k:3 * k + 3, 0]
    genomes = genome_order(table)
    _tiles(rows[0], table, genomes, "dipscan_junction_reads", DIPSCAN,
       f"A  DIPScan, {name}: junction reads", "dipscan_detected",
       "dipscan_other_selected")
    _tiles(rows[1], table, genomes, "flucut_deletion_reads_at_junction",
       FLUCUT, f"B  flucut, {name}: deletion reads at the junction")
    _tiles(rows[2], table, genomes, "flucut_deletion_reads_elsewhere",
       MUTED, f"C  flucut, {name}: deletion reads not at the junction")
  for ax in axes[:, 0]:
    ax.set_xlabel("simulated share of deletion reads (%); 0: no deletion",
            fontsize=7)
    ax.tick_params(axis="x", labelsize=7)
  fig.tight_layout()
  return save_figure(fig, folder, "deletion_detected")


def positions(datasets, folder):
  """Reported minus simulated position of the two ends of the
    deletion, one point per sample (genomes of the truth table)."""
  series = [("DIPScan: first deleted base", "dipscan_start_error", DIPSCAN),
       ("DIPScan: last deleted base", "dipscan_end_error", DIPSCAN),
       ("flucut: start of the gap in depth", "flucut_gap_start_error",
       FLUCUT),
       ("flucut: end of the gap in depth", "flucut_gap_end_error",
       FLUCUT)]
  fig, axes = plt.subplots(1, len(datasets), squeeze=False, sharey=True,
              figsize=(1.5 + 5 * len(datasets), 2.6))
  rng = np.random.default_rng(1)
  largest = max(number(t[c]).abs().max() for t in datasets.values()
         for _, c, _ in series)
  limit = max(15, (largest if largest == largest else 0) + 3)
  for ax, (name, table) in zip(axes[0], datasets.items()):
    known = table[(table["in_truth_table"] == "yes")
           & (table["delvg_read_share"] > 0)]
    for y, (_, column, colour) in enumerate(series):
      values = number(known[column]).dropna()
      ax.scatter(values, y + rng.uniform(-0.25, 0.25, len(values)),
           s=12, color=colour, alpha=0.7, edgecolor="none")
      ax.text(1.02, y, f"n = {len(values)}", va="center", fontsize=7,
          transform=ax.get_yaxis_transform(), color=MUTED)
    ax.axvline(0, color=TRUTH, lw=0.9)
    ax.set_xlim(-limit, limit)
    ax.set_xlabel("reported − simulated position (nt)")
    ax.set_title(name, fontsize=9, loc="left")
  axes[0][0].set_yticks(range(len(series)), [s[0] for s in series])
  axes[0][0].invert_yaxis()
  fig.tight_layout()
  return save_figure(fig, folder, "junction_position")


def _lines(ax, table, column, colour, scale=100.0):
  for _, group in table.groupby("genome"):
    group = group.sort_values("delvg_read_share")
    y = number(group[column]) * scale
    ax.plot(100 * group["delvg_read_share"], y, color=colour, lw=1,
        marker="o", ms=3, alpha=0.75)


def shares(datasets, folder):
  """DIPScan's DelVG proportion, and flucut's share of the segment's
    depth from deletion reads, against the simulated share."""
  fig, axes = plt.subplots(len(datasets), 2, squeeze=False,
              figsize=(9.6, 0.4 + 3.6 * len(datasets)))
  for row, (name, table) in zip(axes, datasets.items()):
    table = table[table["in_truth_table"] == "yes"]
    row[0].plot([0, 100], [0, 100], color=TRUTH, lw=0.9, ls="--")
    _lines(row[0], table[table["dipscan_detected"] == "yes"],
       "dipscan_delvg_share", DIPSCAN)
    row[0].set_xlim(-3, 100)
    row[0].set_ylim(0, 100)
    row[0].set_ylabel("DIPScan: DelVG proportion (%)")
    row[0].set_title(f"{name}: DIPScan, where the deletion is selected "
            "(dashed: simulated)", fontsize=9, loc="left")
    _lines(row[1], table, "flucut_deletion_share_of_depth", FLUCUT)
    row[1].set_xlim(-3, 100)
    row[1].set_ylim(bottom=0)
    row[1].set_ylabel("flucut: depth of the segment from\n"
             "deletion reads (%), not a genome share")
    row[1].set_title(f"{name}: flucut", fontsize=9, loc="left")
  for ax in axes[-1]:
    ax.set_xlabel("simulated share of deletion reads (%)")
  fig.tight_layout()
  return save_figure(fig, folder, "deletion_share")


def depth_effect(by_share, folder):
  """Genomes in which each tool finds the deletion, by simulated share,
    in each simulated dataset. <by_share>: the comparison table."""
  styles = ["-", "--", ":"]
  fig, axes = plt.subplots(1, 2, figsize=(9.6, 3.2), sharey=True)
  panels = [("dipscan_detected", DIPSCAN, "DIPScan: deletion selected"),
       ("flucut_10_or_more_reads", FLUCUT,
       "flucut: 10 or more deletion reads at the junction")]
  for ax, (column, colour, title) in zip(axes, panels):
    for ls, (name, group) in zip(styles, by_share.groupby("subset")):
      ax.plot(100 * group["delvg_read_share"], group[column],
          color=colour, ls=ls, marker="o", ms=3.5, label=name)
    ax.set_title(title, fontsize=9, loc="left")
    ax.set_xlabel("simulated share of deletion reads (%)")
    ax.legend(fontsize=8)
  axes[0].set_ylabel("genomes (of the truth table)")
  axes[0].set_ylim(bottom=-0.3)
  fig.tight_layout()
  return save_figure(fig, folder, "depth_effect")
