#!/usr/bin/env python3
"""The figure of the comparison: per pair (one panel each) and call, the
samples whose call differs between the two arms.

Usage: changes_figure.py <tables dir> <pairs.tsv> <out dir> [name]

Writes <out dir>/<name>.pdf and .png (name: classifier_changes).
"""

import os
import sys

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402

from call_tables import read_pairs, read_tsv  # noqa: E402

# what is drawn, in this order, and the label of each
CALLS = [("clade", "clade"),
         ("pathotype", "pathotype"),
         ("cleavage_site", "HA cleavage site"),
         ("nextclade_qc", "Nextclade QC"),
         ("vadr_pass_set", "VADR pass or fail"),
         ("vadr_fatal_set", "VADR failing alerts"),
         ("flumut_marker_list", "FluMut markers")]

# the style of the manuscript's figures
INK, MUTED, GRID = "#0b0b0b", "#52514e", "#e4e3df"
COLOURS = ["#2c6fbb", "#b8572f", "#4a8c5c", "#7a5ca8"]
plt.rcParams.update({
    "font.size": 9, "axes.edgecolor": MUTED, "axes.labelcolor": INK,
    "xtick.color": MUTED, "ytick.color": MUTED, "axes.spines.top": False,
    "axes.spines.right": False, "axes.grid": True, "grid.color": GRID,
    "grid.linewidth": 0.6, "axes.axisbelow": True, "legend.frameon": False,
    "figure.dpi": 150, "savefig.bbox": "tight", "pdf.fonttype": 42})


def draw(axis, counts, pair, title, colour):
  labels = [label for _, label in CALLS]
  values = [int(counts[(pair, call)]["changed"]) for call, _ in CALLS]
  total = int(counts[(pair, CALLS[0][0])]["samples"])
  spots = list(range(len(labels)))
  axis.barh(spots, values, color=colour, height=0.6)
  axis.grid(axis="y", visible=False)
  axis.set_yticks(spots)
  axis.set_yticklabels(labels)
  axis.invert_yaxis()
  axis.set_xlim(0, max(total, 1))
  axis.set_xlabel(f"samples whose call differs (of {total})")
  axis.set_title(title, fontsize=9, color=INK)
  for spot, value in zip(spots, values):
    axis.text(value + total * 0.012, spot, str(value), va="center",
              fontsize=9)


def main(tables, pairs_path, out_dir, name="classifier_changes"):
  pairs = read_pairs(pairs_path)
  counts = {(r["pair"], r["call"]): r
            for r in read_tsv(os.path.join(tables, "summary_counts.tsv"))}
  os.makedirs(out_dir, exist_ok=True)
  fig, axes = plt.subplots(1, len(pairs), figsize=(4.3 * len(pairs), 3.4),
                           sharey=True, squeeze=False)
  for i, (axis, pair) in enumerate(zip(axes[0], pairs)):
    draw(axis, counts, pair["pair"], pair["title"],
         COLOURS[i % len(COLOURS)])
  fig.tight_layout()
  for suffix in ("pdf", "png"):
    path = os.path.join(out_dir, f"{name}.{suffix}")
    # no creation date in the PDF, so that two runs give the same file
    fig.savefig(path, dpi=200,
                metadata={"CreationDate": None} if suffix == "pdf" else None)
    print(path, file=sys.stderr)


if __name__ == "__main__":
  main(*sys.argv[1:])
