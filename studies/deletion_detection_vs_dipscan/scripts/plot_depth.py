#!/usr/bin/env python3
"""
Depth along the segment with the simulated deletion: one figure per
subset and genome, one panel per simulated share.

Usage:
  plot_depth.py <samples.tsv> <deletions.tsv> <results>

Arguments:
  <samples.tsv>    The samples (work/samples.tsv of the evaluation).
  <deletions.tsv>  The simulated deletions, by genome.
  <results>        The results folder, with samples/<sample>/.

Writes <results>/report/figures/depth/<subset>_<genome>.{png,pdf} for
the samples whose tables exist. Each panel shows the depth of DIPScan's
alignments, the depth of all reads and of the deletion reads as placed
by flucut (200 bins per segment), the simulated deletion (shaded) and
the breakpoints DIPScan selects (dashed).
"""

import os

import pandas as pd
from docopt import docopt

import flucut_outputs as flucut
from style import DIPSCAN, FLUCUT, MUTED, TRUTH, plt, save_figure
from truth import deletion_of


def dipscan_depth(row, segment):
  path = os.path.join(row["dipscan_dir"], "02_coverage",
                      f"{row['label']}_coverage.cov")
  cov = pd.read_csv(path, sep="\t", header=None,
           names=["segment", "position", "depth"])
  return cov[cov["segment"] == segment]


def flucut_depth(row, segment):
  """(bin starts, depth of all reads, depth of the deletion reads)."""
  summary = flucut.summary_json(row["flucut_dir"])
  for cov in summary["all"]["coverage"]:
    if cov["reference"] == segment:
      bands = cov["depth"]
      total = [sum(v) for v in zip(*bands.values())]
      deletion = bands.get("deletion", [0] * len(total))
      return cov["positions"], total, deletion
  return [], [], []


def selected(results, sample, segment):
  table = pd.read_csv(os.path.join(results, "samples", sample,
                                   "segments.tsv"), sep="\t",
                      keep_default_na=False)
  row = table[table["segment"] == segment].iloc[0]
  spans = [s for column in ("dipscan_selected", "dipscan_other_selected")
      for s in str(row[column]).split(";") if s]
  return [tuple(int(v) for v in s.split("-")) for s in spans]


def panel(ax, results, row, deletion):
  cov = dipscan_depth(row, deletion.segment)
  starts, total, dele = flucut_depth(row, deletion.segment)
  if float(row["delvg_read_share"]) > 0:
    ax.axvspan(deletion.first, deletion.last, color=TRUTH, alpha=0.1,
         lw=0)
  ax.plot(cov["position"], cov["depth"].clip(lower=0.8), color=DIPSCAN,
      lw=1, label="DIPScan: aligned reads")
  ax.step(starts, [max(v, 0.8) for v in total], where="post", color=MUTED,
      lw=1, label="flucut: all reads")
  ax.step(starts, [max(v, 0.8) for v in dele], where="post", color=FLUCUT,
      lw=1.2, label="flucut: deletion reads")
  for first, last in selected(results, row["sample"],
                                 deletion.segment):
    for x in (first, last):
      ax.axvline(x, color=DIPSCAN, lw=0.9, ls="--")
  ax.set_yscale("log")
  ax.set_ylim(bottom=0.5)
  ax.set_title(f"{100 * float(row['delvg_read_share']):.0f}% deletion reads",
        fontsize=9, loc="left")
  ax.tick_params(labelsize=7)


def plot_genome(results, rows, deletion, out, name):
  rows = rows.sort_values("delvg_read_share", key=lambda s: s.astype(float))
  n = len(rows)
  ncols = min(n, 5)
  nrows = -(-n // ncols)
  fig, axes = plt.subplots(nrows, ncols, squeeze=False, sharey=True,
              figsize=(max(3 * ncols, 8), 2.6 * nrows + 0.6))
  for ax, (_, row) in zip(axes.flat, rows.iterrows()):
    panel(ax, results, row, deletion)
  for ax in axes.flat[n:]:
    ax.set_visible(False)
  for ax in axes[:, 0]:
    ax.set_ylabel("depth")
  handles, labels = axes.flat[0].get_legend_handles_labels()
  handles += [plt.Rectangle((0, 0), 1, 1, color=TRUTH, alpha=0.1),
        plt.Line2D([], [], color=DIPSCAN, lw=0.9, ls="--")]
  labels += ["simulated deletion", "DIPScan: selected breakpoints"]
  fig.legend(handles, labels, loc="lower center", ncol=5, fontsize=8,
       bbox_to_anchor=(0.5, -0.04))
  fig.suptitle(f"{name}: {deletion.segment} {deletion.positions}",
        fontsize=10, x=0.01, ha="left")
  fig.tight_layout()
  return save_figure(fig, out, name, dpi=85)


def plot_depth(samples_path, deletions, results):
  samples = pd.read_csv(samples_path, sep="\t", dtype=str,
                        keep_default_na=False)
  out = os.path.join(results, "report", "figures", "depth")
  for (subset, genome), rows in samples.groupby(["subset", "genome"]):
    sources = [os.path.join(results, "samples", s, "segments.tsv")
               for s in rows["sample"]]
    if not all(os.path.exists(s) for s in sources):
      continue
    print(plot_genome(results, rows, deletion_of(deletions, genome), out,
                      f"{subset}_{genome}"))


if __name__ == "__main__":
  args = docopt(__doc__, version="plot_depth.py 1.0")
  plot_depth(args["<samples.tsv>"], args["<deletions.tsv>"],
             args["<results>"])
