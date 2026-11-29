#!/usr/bin/env python3
"""The three junction features against their nulls, as figures.

Usage: figures.py --results DIR

Reads the distribution tables of junction_tables.py and writes PDF and PNG
into DIR/figures/:
  microhomology   share of junctions by microhomology length
  primer_proximity  distance to the nearest internal priming site, and to
                  the terminal primers
  recurrence      number of other runs in which a junction recurs, and the
                  share of junction reads two libraries have in common, by
                  type of pair
"""
import argparse
import os

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402

OBSERVED = "#257de0"
NULL = "#f47230"
NULL2 = "#00b894"
TEXT = "#333333"
GRID = "#e6e6e6"

plt.rcParams.update({
    "font.size": 8, "axes.titlesize": 9, "axes.labelsize": 8,
    "axes.edgecolor": "#999999", "axes.labelcolor": TEXT,
    "xtick.color": TEXT, "ytick.color": TEXT, "legend.frameon": False,
    "pdf.fonttype": 42, "svg.fonttype": "none"})


def read_tsv(path: str) -> pd.DataFrame:
  return pd.read_csv(path, sep="\t", keep_default_na=False)


def style(ax, ylabel: str) -> None:
  ax.spines[["top", "right"]].set_visible(False)
  ax.yaxis.grid(True, color=GRID, linewidth=0.6)
  ax.set_axisbelow(True)
  ax.set_ylabel(ylabel)


def bars(ax, labels, series) -> None:
  """Grouped bars: series = [(name, values, colour), ...]."""
  x = np.arange(len(labels))
  w = 0.8 / len(series)
  for k, (name, values, colour) in enumerate(series):
    ax.bar(x + (k - (len(series) - 1) / 2) * w, values, width=w * 0.92,
           color=colour, label=name, linewidth=0)
  ax.set_xticks(x)
  ax.set_xticklabels(labels)


def shared_legend(fig, ax, rows: int = 1) -> None:
  """One legend for the figure, under the panels."""
  handles, labels = ax.get_legend_handles_labels()
  fig.legend(handles, labels, loc="lower center", ncol=len(labels),
             fontsize=7, bbox_to_anchor=(0.5, 0.0))
  fig.tight_layout(rect=(0, 0.07 * rows, 1, 1))


def save(fig, out: str, name: str) -> None:
  # no creation date in the PDF, so that two runs give the same file
  fig.savefig(os.path.join(out, f"{name}.pdf"), dpi=200,
              metadata={"CreationDate": None})
  fig.savefig(os.path.join(out, f"{name}.png"), dpi=200)
  plt.close(fig)


def microhomology(res: str, out: str) -> None:
  d = read_tsv(os.path.join(res, "microhomology_distribution.tsv"))
  sets = list(dict.fromkeys(d["set"]))
  fig, axes = plt.subplots(1, len(sets), figsize=(7.2, 2.6), sharey=True)
  for ax, s in zip(np.atleast_1d(axes), sets):
    g = d[d["set"] == s]
    bars(ax, g["microhomology"],
         [("observed", g["observed_share"], OBSERVED),
          ("null: left breakpoint of one junction, right breakpoint of "
           "another junction of the same sample", g["null_share"],
           NULL)])
    ax.set_title(f"{s} ({g['observed'].sum():,})", loc="left")
    ax.set_xlabel("bases shared by the two breakpoints")
    style(ax, "share of junctions" if ax is np.atleast_1d(axes)[0]
          else "")
  shared_legend(fig, np.atleast_1d(axes)[0])
  save(fig, out, "microhomology")


def primer_proximity(res: str, out: str) -> None:
  d = read_tsv(os.path.join(res, "proximity_distribution.tsv"))
  s = "junctions with >= 2 reads"
  d = d[d["set"] == s]
  fig, (a1, a2) = plt.subplots(1, 2, figsize=(7.2, 2.8),
                               gridspec_kw={"width_ratios": [1.3, 1]})
  site = d[d["to"] == "nearest internal priming site of the sample"]
  other = d[d["to"].str.startswith("nearest internal priming site; null")]
  bars(a1, site["distance"],
       [("observed", site["observed_share"], OBSERVED),
        ("null: deletion placed at random", site["null_share"], NULL),
        ("null: sites of another sample", other["null_share"].to_numpy(),
         NULL2)])
  a1.set_title("nearest internal priming site of the sample", loc="left")
  a1.set_xlabel("bases from the nearer breakpoint")
  a1.tick_params(axis="x", labelrotation=45)
  style(a1, "share of junctions")
  term = d[d["to"] == "terminal primer"]
  term = term[term["distance"] != "<=0"]
  bars(a2, term["distance"],
       [("observed", term["observed_share"], OBSERVED),
        ("null: deletion placed at random", term["null_share"], NULL)])
  a2.set_title("terminal primer", loc="left")
  a2.set_xlabel("bases from the nearer breakpoint")
  a2.tick_params(axis="x", labelrotation=45)
  style(a2, "")
  fig.suptitle(f"Distance of junction breakpoints to the primers ({s})",
               x=0.01, ha="left", fontsize=9)
  shared_legend(fig, a1)
  save(fig, out, "primer_proximity")


def recurrence(res: str, out: str) -> None:
  d = read_tsv(os.path.join(res, "recurrence_distribution.tsv"))
  pairs = read_tsv(os.path.join(res, "library_pairs.tsv"))
  fig, (a1, a2) = plt.subplots(1, 2, figsize=(7.2, 2.8),
                               gridspec_kw={"width_ratios": [1.2, 1]})
  g = d[d["recurs_in"] == "other isolates in other runs"]
  bars(a1, g["count"], [("observed", g["observed_share"], OBSERVED),
                        ("null: breakpoints paired at random",
                         g["null_share"], NULL)])
  a1.set_title("independent libraries (other isolate, other run)",
               loc="left")
  a1.set_xlabel("libraries in which the junction recurs")
  style(a1, "share of junctions")
  order = ["same isolate", "other isolate, same run",
           "other isolate, other run"]
  rng = np.random.default_rng(0)       # horizontal jitter only
  for k, t in enumerate(order):
    v = pairs.loc[pairs["type"] == t, "shared_read_share"].to_numpy()
    x = k + rng.uniform(-0.25, 0.25, size=v.size)
    a2.scatter(x, v, s=8 if v.size < 50 else 2, color=OBSERVED,
               alpha=1 if v.size < 50 else 0.35, linewidths=0)
    if v.size:
      a2.hlines(np.median(v), k - 0.32, k + 0.32, color=TEXT,
                linewidth=1.2)
      a2.text(k, 1.02, f"n = {v.size:,}", ha="center", fontsize=7,
              color=TEXT)
  a2.set_xticks(range(len(order)))
  a2.set_xticklabels(["same\nisolate", "other isolate,\nsame run",
                      "other isolate,\nother run"])
  a2.set_ylim(0, 1.08)
  a2.set_title("pairs of libraries", loc="left")
  style(a2, "share of junction reads in shared junctions")
  shared_legend(fig, a1)
  save(fig, out, "recurrence")


def main() -> None:
  p = argparse.ArgumentParser(description=__doc__,
                              formatter_class=argparse.RawTextHelpFormatter)
  p.add_argument("--results", required=True)
  a = p.parse_args()
  out = os.path.join(a.results, "figures")
  os.makedirs(out, exist_ok=True)
  microhomology(a.results, out)
  primer_proximity(a.results, out)
  recurrence(a.results, out)
  print(f"figures written to {out}")


if __name__ == "__main__":
  main()
