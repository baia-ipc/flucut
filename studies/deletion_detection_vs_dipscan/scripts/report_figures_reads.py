"""Figures of the report about single reads: how flucut classifies the
junction reads of DIPScan, and the primers it reports on reads which
have none. Same conventions as report_figures.py."""

import numpy as np

from report_data import genome_order
from style import MUTED, READ_CLASSES, plt, save_figure

PARTS = [("of_them_flucut_deletion", "deletion"),
    ("of_them_flucut_internal", "internal"),
    ("of_them_flucut_other", "other")]


def agreement(datasets, folder):
  """Of the reads aligned across the simulated junction by DIPScan,
    the share in each flucut class; per genome, all shares together."""
  fig, axes = plt.subplots(1, len(datasets), squeeze=False, sharey=True,
              figsize=(3.4 + 4.2 * len(datasets), 4.2))
  for ax, (name, table) in zip(axes[0], datasets.items()):
    genomes = genome_order(table)
    sums = (table.groupby("genome")[[c for c, _ in PARTS]].sum()
        .loc[genomes["genome"]])
    total = sums.sum(axis=1)
    left = np.zeros(len(sums))
    for column, cls in PARTS:
      width = np.where(total > 0, 100 * sums[column] / total.clip(lower=1), 0)
      ax.barh(range(len(sums)), width, left=left, height=0.7,
          color=READ_CLASSES[cls], edgecolor="white", lw=0.8,
          label=cls)
      left += width
    for y, n in enumerate(total):
      ax.text(102, y, f"{int(n):,}", va="center", fontsize=7,
          color=MUTED)
    ax.set_xlim(0, 100)
    ax.set_xlabel("junction reads of DIPScan, by flucut class (%)")
    ax.set_title(f"{name} (right: reads)", fontsize=9, loc="left")
    ax.grid(axis="y", visible=False)
  axes[0][0].set_yticks(range(len(genomes)), genomes["label"], fontsize=7.5)
  axes[0][0].invert_yaxis()
  axes[0][-1].legend(fontsize=8, loc="lower center", ncol=3,
           bbox_to_anchor=(0.5, -0.32))
  fig.tight_layout()
  return save_figure(fig, folder, "junction_reads_by_class")


def primers(datasets, folder):
  """Share of the reads written in which flucut reports a primer, and
    share it classifies as internally primed; one point per sample, by
    subtype. The reads contain no primer."""
  series = [("flucut_reads_with_primer_share", "#0b0b0b",
       "a primer reported"),
       ("flucut_internal_share", READ_CLASSES["internal"],
       "class internal")]
  fig, axes = plt.subplots(1, len(datasets), squeeze=False, sharey=True,
              figsize=(1.2 + 4 * len(datasets), 3.2))
  rng = np.random.default_rng(1)
  for ax, (name, table) in zip(axes[0], datasets.items()):
    subtypes = sorted(table["subtype"].unique())
    for x, subtype in enumerate(subtypes):
      group = table[table["subtype"] == subtype]
      for k, (column, colour, label) in enumerate(series):
        ax.scatter(x + (k - 0.5) * 0.36
             + rng.uniform(-0.12, 0.12, len(group)),
             100 * group[column], s=10, color=colour,
             alpha=0.6, edgecolor="none",
             label=label if x == 0 else None)
    ax.set_xticks(range(len(subtypes)), subtypes)
    ax.set_ylim(bottom=0)
    ax.set_title(name, fontsize=9, loc="left")
    ax.grid(axis="x", visible=False)
  axes[0][0].set_ylabel("reads written by flucut (%)")
  axes[0][0].legend(fontsize=8)
  fig.tight_layout()
  return save_figure(fig, folder, "primers_on_primer_free_reads")
