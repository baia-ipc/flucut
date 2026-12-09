#!/usr/bin/env python3
"""The figures of the run.

Usage: figures.py

Reads the tables of results/ and writes PDF and PNG into
results/figures/:
  motifs_found        the motifs of the consensus of the first arm and
                      how many samples carry each
  arms_against_reads  each arm against the motif of the reads, how the
                      motif of each arm reads, and how far the consensus
                      is from the reads in bases
  depth_by_class      depth of each class of reads around the site
  ends_and_junctions  where the reads of each class begin, and where the
                      sides of the deletion junctions fall
  error_against       the reading of the consensus against the share of
                      each class, the reads over the site and their
                      indel rate
  indel_rate          the indel rate of the reads at the site against a
                      control window of the same width
"""

import os

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402
import run_files  # noqa: E402
from studylib.tables import read_frame  # noqa: E402

INK, MUTED, GRID = "#0b0b0b", "#52514e", "#e4e3df"
OK, BAD, SITE = "#0ca30c", "#d03b3b", "#c98500"
READING_COLOURS = {"multibasic": "#0ca30c", "monobasic": "#0f8b8d",
                   "frameshifted": "#d03b3b", "ambiguous": "#c98500",
                   "truncated": "#8a8985", "other": "#03215a"}
CLASS_COLOURS = ["#2a78d6", "#d55181", "#6250d6", "#b9b8b2", "#0f8b8d",
                 "#c98500", "#03215a"]
GROUP_COLOURS = ["#0a72f5", "#d55181", "#8a8985", "#0ca30c"]
ORDER = ["multibasic", "monobasic", "ambiguous", "frameshifted",
         "truncated", "other"]

plt.rcParams.update({
    "font.size": 9, "axes.edgecolor": MUTED, "axes.labelcolor": INK,
    "xtick.color": MUTED, "ytick.color": MUTED, "axes.spines.top": False,
    "axes.spines.right": False, "axes.grid": True, "grid.color": GRID,
    "grid.linewidth": 0.6, "axes.axisbelow": True, "legend.frameon": False,
    "figure.dpi": 150, "savefig.bbox": "tight", "pdf.fonttype": 42})


def save(fig, folder, name):
  os.makedirs(folder, exist_ok=True)
  fig.savefig(os.path.join(folder, f"{name}.pdf"))
  fig.savefig(os.path.join(folder, f"{name}.png"), dpi=130)
  plt.close(fig)
  print(f"written: {os.path.join(folder, name)}.pdf and .png")


def colours_of(values, palette):
  return {v: palette[i % len(palette)] for i, v in enumerate(sorted(values))}


def group_column(samples):
  """The column the samples are coloured by, if the dataset gives one."""
  return "chemistry" if "chemistry" in samples.columns else None


def motifs_found(samples, first, folder):
  counts = (samples.groupby([f"motif_{first}", f"reading_{first}"])
            .size().reset_index(name="samples").sort_values("samples"))
  fig, ax = plt.subplots(figsize=(8, 0.3 * len(counts) + 1.4))
  readings = counts[f"reading_{first}"]
  ax.barh(range(len(counts)), counts.samples,
          color=[READING_COLOURS.get(r, MUTED) for r in readings])
  ax.set_yticks(range(len(counts)))
  ax.set_yticklabels(counts[f"motif_{first}"], fontfamily="monospace",
                     fontsize=7.5)
  for i, n in enumerate(counts.samples):
    ax.text(n + max(counts.samples) * 0.01, i, str(n), va="center",
            fontsize=7.5, color=MUTED)
  ax.set_xlabel("samples")
  ax.grid(axis="y", visible=False)
  seen = [r for r in ORDER if r in set(readings)]
  ax.legend(handles=[plt.Line2D([], [], color=READING_COLOURS[r], lw=6)
                     for r in seen], labels=seen, loc="lower right",
            fontsize=8)
  fig.tight_layout()
  save(fig, folder, "motifs_found")


def arms_against_reads(samples, arms, site_nt, folder):
  fig, axes = plt.subplots(1, 3, figsize=(13, 3.6))
  labels = {"yes": "agrees with the reads", "no": "differs from the reads",
            "": "no motif in the consensus"}
  colours = {"yes": OK, "no": BAD, "": MUTED}
  names = [a[0] for a in arms]
  known = samples[samples.truth_state != "no reads"]
  for i, arm in enumerate(names):
    bottom = 0
    for value in ("yes", "no", ""):
      n = int((known[f"agrees_{arm.lower()}"] == value).sum())
      if not n:
        continue
      axes[0].bar(i, n, bottom=bottom, color=colours[value], width=0.6,
                  label=labels[value] if i == 0 else None)
      axes[0].text(i, bottom + n / 2, str(n), ha="center", va="center",
                   color="white", fontsize=9, fontweight="bold")
      bottom += n
  axes[0].set_xticks(range(len(names)))
  axes[0].set_xticklabels([f"arm {n}" for n in names])
  axes[0].set_ylabel("samples")
  axes[0].set_title("consensus against the reads", fontsize=9, loc="left")
  axes[0].legend(fontsize=8, loc="upper center", ncol=1,
                 bbox_to_anchor=(0.5, -0.12))
  axes[0].grid(axis="x", visible=False)
  axes[0].set_ylim(0, max(1, len(known)) * 1.08)
  for i, arm in enumerate(names):
    bottom = 0
    for reading in ORDER:
      n = int((samples[f"reading_{arm.lower()}"] == reading).sum())
      if not n:
        continue
      axes[1].bar(i, n, bottom=bottom, color=READING_COLOURS[reading],
                  width=0.6, label=reading if i == 0 else None)
      axes[1].text(i, bottom + n / 2, str(n), ha="center", va="center",
                   color="white", fontsize=9, fontweight="bold")
      bottom += n
  axes[1].set_xticks(range(len(names)))
  axes[1].set_xticklabels([f"arm {n}" for n in names])
  axes[1].set_title("how the motif reads", fontsize=9, loc="left")
  axes[1].legend(fontsize=8, loc="upper center", ncol=3,
                 bbox_to_anchor=(0.5, -0.12))
  axes[1].grid(axis="x", visible=False)
  axes[1].set_ylim(0, max(1, len(samples)) * 1.08)
  diff = pd.to_numeric(samples.reads_minus_consensus_nt.replace("", np.nan),
                       errors="coerce").dropna().astype(int)
  counts = diff.value_counts().sort_index()
  axes[2].bar(counts.index, counts.values, width=0.6,
              color=[OK if k == 0 else BAD for k in counts.index])
  for k, n in counts.items():
    axes[2].text(k, n, f" {n}", ha="center", va="bottom", fontsize=8,
                 color=MUTED)
  axes[2].set_xticks(sorted(counts.index))
  axes[2].set_xlabel(f"bases the reads have more (+) or fewer (−)\n"
                     f"than the consensus of arm {names[0]}, over "
                     f"{site_nt} bases")
  axes[2].set_ylabel("samples")
  axes[2].set_title("how far the consensus is out", fontsize=9, loc="left")
  axes[2].grid(axis="x", visible=False)
  axes[2].set_ylim(0, max(counts.values) * 1.15)
  fig.tight_layout()
  save(fig, folder, "arms_against_reads")


def depth_by_class(depth, samples, classes, first, label, control, folder):
  """One panel for each class, four to a row, so that the figure keeps
  its type size when it is printed at the width of a page."""
  columns = min(4, len(classes))
  rows = -(-len(classes) // columns)
  fig, axes = plt.subplots(rows, columns, figsize=(6.5, 2.2 * rows),
                           sharex=True, sharey=True, squeeze=False)
  colours = colours_of(classes, CLASS_COLOURS)
  shifted = set(samples[samples[f"reading_{first}"] == "frameshifted"]
                .sample_id)
  for k, (ax, cls) in enumerate(zip(axes.flat, classes)):
    d = depth[depth["class"] == cls]
    drawn = 0
    for sid, g in d.groupby("sample_id"):
      g = g.sort_values("offset")
      base = g[g.offset.between(-control - 10, -control + 10)].depth.median()
      if not base or np.isnan(base):
        continue
      ax.plot(g.offset, g.depth / base,
              color=BAD if sid in shifted else colours[cls],
              lw=1.0 if sid in shifted else 0.5,
              alpha=0.9 if sid in shifted else 0.25)
      drawn += 1
    ax.axvline(0, color=SITE, lw=1, ls="--")
    ax.set_yscale("log")
    ax.set_ylim(1e-4, 20)
    ax.set_xlim(-control, control)
    ax.set_xticks([-control, 0, control])
    ax.set_title(f"{'ABCDEFGHI'[k]}  {cls.replace('_', ' ')}\n"
                 f"({drawn} samples)", fontsize=7, loc="left")
    ax.tick_params(labelsize=7)
  for ax in axes[-1]:
    ax.set_xlabel(f"bases from the {label}", fontsize=7)
  for ax in axes[:, 0]:
    ax.set_ylabel(f"depth / depth {control}\nbases upstream", fontsize=7)
  for ax in axes.flat[len(classes):]:
    ax.set_visible(False)
  axes[0][0].legend(handles=[plt.Line2D([], [], color=SITE, lw=1, ls="--"),
                             plt.Line2D([], [], color=BAD, lw=1.2)],
                    labels=[label, f"frameshifted in arm {first.upper()}"],
                    fontsize=6, loc="lower left")
  fig.tight_layout()
  save(fig, folder, "depth_by_class")


def ends_and_junctions(ends, junctions, classes, label, folder):
  fig, axes = plt.subplots(1, 2, figsize=(11, 3.2))
  bins = np.arange(-1200, 1210, 20)
  colours = colours_of(classes, CLASS_COLOURS)
  starts = ends[ends.side == "start"]
  for cls in classes:
    g = starts[starts["class"] == cls]
    total = g.reads.sum()
    if not total:
      continue
    h, _ = np.histogram(g.offset, bins=bins, weights=g.reads)
    axes[0].step(bins[:-1], h / total, where="post", lw=1.1,
                 color=colours[cls], label=cls)
  axes[0].axvline(0, color=SITE, lw=1, ls="--")
  axes[0].set_xlabel(f"start of a read, bases from the {label}")
  axes[0].set_ylabel("share of the reads of the class")
  axes[0].set_title("where the reads of each class begin", fontsize=9,
                    loc="left")
  axes[0].set_xlim(-1200, 1200)
  axes[0].legend(fontsize=8)
  sides, weights = [], []
  for r in junctions.itertuples():
    for side in (r.from_offset, r.to_offset):
      if side != "" and side == side:
        sides.append(float(side))
        weights.append(r.reads)
  if sides:
    h, _ = np.histogram(sides, bins=bins, weights=weights)
    axes[1].bar(bins[:-1], h / sum(weights), width=19, align="edge",
                color=CLASS_COLOURS[2], lw=0)
  axes[1].axvline(0, color=SITE, lw=1, ls="--")
  axes[1].set_xlabel(f"side of a deletion junction, bases from the {label}")
  axes[1].set_ylabel("share of the junction reads")
  axes[1].set_title("where the deletion junctions fall", fontsize=9,
                    loc="left")
  axes[1].set_xlim(-1200, 1200)
  fig.tight_layout()
  save(fig, folder, "ends_and_junctions")


def error_against(samples, classes, first, spanning, group, folder):
  s = samples.copy()
  s["shifted"] = s[f"reading_{first}"] == "frameshifted"
  panels = [(f"{c}_share", f"share of the {c} reads", False)
            for c in classes if c != spanning]
  panels += [(f"spanning_{spanning}", f"{spanning} reads over the site",
              True),
             ("site_indel_rate",
              f"indel rate of the {spanning} reads at the site", False)]
  values = sorted(set(s[group])) if group else [""]
  colours = colours_of(values, GROUP_COLOURS)
  fig, axes = plt.subplots(1, len(panels), figsize=(4.4 * len(panels), 3.4))
  rng = np.random.default_rng(0)
  for ax, (column, label, log) in zip(axes, panels):
    x = pd.to_numeric(s[column].replace("", np.nan), errors="coerce")
    for value in values:
      g = s[s[group] == value] if group else s
      ax.scatter(x[g.index].clip(lower=0.5 if log else None),
                 rng.normal(0, 0.05, len(g)) + g.shifted.astype(int),
                 s=24, lw=0.6, edgecolor="white", alpha=0.85,
                 color=colours[value],
                 label=value if ax is axes[0] else None)
    if log:
      ax.set_xscale("log")
    ax.set_yticks([0, 1])
    ax.set_yticklabels(["motif can be read", "frameshifted"])
    ax.set_ylim(-0.4, 1.4)
    ax.set_xlabel(label)
    ax.grid(axis="y", visible=False)
  if group:
    axes[0].legend(fontsize=8, loc="center left", title=group,
                   title_fontsize=8)
  fig.tight_layout()
  save(fig, folder, "error_against")


def indel_rate(samples, site_nt, control, group, folder):
  fig, ax = plt.subplots(figsize=(4.6, 4.2))
  s = samples[(samples.site_indel_rate != "")
              & (samples.control_indel_rate != "")]
  values = sorted(set(s[group])) if group else [""]
  colours = colours_of(values, GROUP_COLOURS)
  for value in values:
    g = s[s[group] == value] if group else s
    ax.scatter(g.control_indel_rate.astype(float),
               g.site_indel_rate.astype(float), s=26, lw=0.6,
               edgecolor="white", alpha=0.85, color=colours[value],
               label=f"{value} ({len(g)})" if group else f"{len(g)} samples")
  ax.plot([0, 1], [0, 1], color=MUTED, lw=0.8, ls="--")
  ax.set_xlim(0, 1)
  ax.set_ylim(0, 1)
  ax.set_xlabel(f"control window, {control} bases upstream")
  ax.set_ylabel("the site")
  ax.set_title(f"reads with an insertion or a deletion\n"
               f"in a window of {site_nt} bases", fontsize=9, loc="left")
  ax.legend(fontsize=8, loc="lower right")
  fig.tight_layout()
  save(fig, folder, "indel_rate")


def main():
  conf = run_files.settings()
  site = run_files.site(conf)
  arms = run_files.arms(conf)
  classes = run_files.classes(conf)
  spanning = conf["reads"]["spanning"]
  control = int(conf["reads"]["control_offset"])
  results = f"{run_files.out()}/results"
  folder = f"{results}/figures"
  first = arms[0][0].lower()

  def table(name):
    path = f"{results}/{name}"
    return read_frame(path) if os.path.exists(path) else pd.DataFrame()

  samples = table("samples.tsv")
  group = group_column(samples)
  motifs_found(samples, first, folder)
  arms_against_reads(samples, arms, site.site_nt, folder)
  error_against(samples, classes, first, spanning, group, folder)
  indel_rate(samples, site.site_nt, control, group, folder)
  depth = table("site_depth.tsv.gz")
  if len(depth):
    depth_by_class(depth, samples, classes, first, site.label, control,
                   folder)
  ends, junctions = table("read_ends.tsv.gz"), table("junctions.tsv")
  if len(ends) and len(junctions):
    ends_and_junctions(ends, junctions, classes, site.label, folder)


if __name__ == "__main__":
  main()
