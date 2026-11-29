#!/usr/bin/env python3
"""Depth along each segment, arm A against arms B, C and D, one figure per
sample.

Usage:
  plot_depth.py
After compare_sample.py. Reads compare_<arm>/{depth.tsv.gz,segments.tsv,
differences.tsv} of each sample and writes
results/figures/depth/<sample>.{png,pdf} (the sample name with _ for /).

Each panel is one segment, on the positions of the consensus of arm A:
the depth of IRMA in A (all reads) and in each arm (at the aligned
position), the depth of the deletion reads alone (mapped to the
consensus of A), MIN_CONS_SUPPORT (50) as a dashed line, the two sides
of each deletion junction (post-hoc tool, clusters of 20 reads or more)
as vertical lines, and the differing positions as ticks below the axis,
one row per arm.
"""

import os
import sys

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import pandas as pd  # noqa: E402

import layout as arms  # noqa: E402
from studylib.tables import read_frame  # noqa: E402
from style import (CLASS_COLOURS, CLASS_LABELS, COLOURS,  # noqa: E402
                   save_figure)



def junctions(text):
  out = []
  for item in str(text).split():
    span, reads = item.rsplit(":", 1)
    a, b = span.split("-")
    out.append((None if a == "None" else int(a),
                None if b == "None" else int(b), int(reads)))
  return out


def compared_arms(sid):
  """The arms (b, c, d) with a comparison of this sample."""
  return [a for a in arms.ARMS
          if os.path.exists(f"{arms.comparison_dir(a, sid)}/differences.tsv")]


def read_arm(sid, arm):
  """The depth, segments and differences of an arm, columns named for
  arm b (layout.py)."""
  base = arms.comparison_dir(arm, sid)
  out = []
  for name in ("depth.tsv.gz", "segments.tsv", "differences.tsv"):
    path = f"{base}/{name}"
    t = pd.read_csv(path, sep="\t") if name.startswith("depth") \
        else read_frame(path)
    out.append(t.rename(columns=lambda c: arms.from_arm(c, arm)))
  out[2]["pos_a"] = pd.to_numeric(out[2].pos_a, errors="coerce").fillna(
      pd.to_numeric(out[2].near_a, errors="coerce"))
  return out


def plot_sample(sid):
  tables = {a: read_arm(sid, a) for a in compared_arms(sid)}
  first = next(iter(tables.values()))
  depth, segs = first[0], first[1]
  fig, axes = plt.subplots(2, 4, figsize=(15, 7.4), sharey=True)
  for ax, (_, s) in zip(axes.flat, segs.iterrows()):
    ax.set_title(f"{s.segment} {s.gene}", fontsize=9, loc="left")
    d = depth[depth.segment == s.segment]
    if d.empty:
      ax.text(0.5, 0.5, s.status, ha="center", va="center",
              transform=ax.transAxes, color=COLOURS["muted"])
      continue
    ax.fill_between(d.pos_a, d.depth_a.clip(lower=0.8), 0.8,
                    color=COLOURS["a"], alpha=0.25, lw=0)
    ax.plot(d.pos_a, d.depth_a.clip(lower=0.8), color=COLOURS["a"],
            lw=1, label="A: all reads")
    for a, (dp, _, _) in tables.items():
      x = dp[dp.segment == s.segment]
      ax.plot(x.pos_a, x.depth_b.clip(lower=0.8), color=COLOURS[a],
              lw=1.2, label=f"{a.upper()}: {arms.ARMS[a]['reads']}")
    ax.plot(d.pos_a, d.depth_deletion_reads.clip(lower=0.8),
            color=COLOURS["deletion"], lw=0.8, ls=(0, (2, 1)),
            label="deletion reads")
    ax.axhline(50, color=COLOURS["muted"], lw=0.7, ls="--")
    top = max(d.depth_a.max(), 100)
    if s.junctions:
      widest = max(r for _, _, r in junctions(s.junctions))
      for a, b, r in junctions(s.junctions):
        for x in (a, b):
          if x is not None:
            ax.axvline(x, color=COLOURS["junction"], lw=0.6,
                       alpha=0.25 + 0.6 * r / widest)
    for row, (a, (_, _, diffs)) in enumerate(tables.items()):
      sd = diffs[diffs.segment == s.segment]
      for cls, g in sd.groupby("class"):
        ax.plot(g.pos_a, [0.55 * 0.62 ** row] * len(g), "|",
                color=CLASS_COLOURS[cls], ms=6, mew=1.1,
                clip_on=False)
    ax.set_yscale("log")
    ax.set_ylim(0.5 * 0.62 ** len(tables), top * 2)
    ax.set_xlim(0, len(d) + 1)
    ax.tick_params(labelsize=7)
  for ax in axes[:, 0]:
    ax.set_ylabel("depth")
  for ax in axes[1, :]:
    ax.set_xlabel("position (consensus of A)")
  handles, labels = axes.flat[0].get_legend_handles_labels()
  handles += [plt.Line2D([], [], color=COLOURS["junction"], lw=1),
              plt.Line2D([], [], color=COLOURS["muted"], lw=0.7, ls="--")]
  labels += ["deletion junction", "MIN_CONS_SUPPORT 50"]
  for cls, c in CLASS_COLOURS.items():
    handles.append(plt.Line2D([], [], color=c, marker="|", ls="",
                              ms=8, mew=1.5))
    labels.append(CLASS_LABELS[cls])
  fig.legend(handles, labels, loc="lower center", ncol=4, fontsize=8,
             bbox_to_anchor=(0.5, 0.0))
  fig.suptitle(sid, fontsize=10, x=0.01, ha="left")
  fig.tight_layout(rect=(0, 0.14, 1, 1))
  return save_figure(fig, f"{arms.figures_dir()}/depth",
                     sid.replace("/", "_"), dpi=85)


def main():
  for r in arms.samples():
    if compared_arms(r["sample_id"]):
      print(plot_sample(r["sample_id"]))


if __name__ == "__main__":
  main()
