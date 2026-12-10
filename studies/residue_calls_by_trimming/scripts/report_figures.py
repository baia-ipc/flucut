"""Figures of the report (matplotlib). Each function draws one
figure and returns it; save_figure writes it as PDF and PNG."""

import os

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402

from outcomes import CLASS_COLOURS, COLOURS, OUTCOMES

INK, MUTED, GRID = "#0b0b0b", "#52514e", "#e4e3df"
plt.rcParams.update({
    "font.size": 9, "axes.edgecolor": MUTED, "axes.labelcolor": INK,
    "xtick.color": MUTED, "ytick.color": MUTED, "axes.spines.top": False,
    "axes.spines.right": False, "axes.grid": True, "grid.color": GRID,
    "grid.linewidth": 0.6, "axes.axisbelow": True, "legend.frameon": False,
    "figure.dpi": 150, "savefig.bbox": "tight", "pdf.fonttype": 42})


def save_figure(fig, folder: str, name: str) -> str:
  """Write <name>.pdf and <name>.png; return the PNG path."""
  os.makedirs(folder, exist_ok=True)
  fig.savefig(os.path.join(folder, f"{name}.pdf"))
  png = os.path.join(folder, f"{name}.png")
  fig.savefig(png, dpi=200)
  plt.close(fig)
  return png


def save_png(fig, folder: str, name: str, dpi: int = 100) -> str:
  """Write <name>.png only (for the many small plots); return its
    path."""
  os.makedirs(folder, exist_ok=True)
  png = os.path.join(folder, f"{name}.png")
  fig.savefig(png, dpi=dpi)
  plt.close(fig)
  return png


def outcome_bars(counts: pd.DataFrame, rules):
  """Outcome counts by role: one stacked horizontal bar per role."""
  roles = [r for r in ["artefact", "control", "conflict"]
           if r in set(counts.role)]
  fig, ax = plt.subplots(figsize=(8, 0.9 + 0.7 * len(roles)))
  widest = counts.total.max()
  for i, role in enumerate(roles):
    row = counts[counts.role == role].iloc[0]
    left = 0
    for o in OUTCOMES:
      n = int(row.get(o, 0))
      if not n:
        continue
      ax.barh(i, n, left=left, color=COLOURS[o], height=0.6,
              edgecolor="white", linewidth=2)
      if n / widest > 0.04:
        ax.text(left + n / 2, i, str(n), ha="center", va="center",
                color="white", fontsize=8, fontweight="bold")
      left += n
    ax.text(left + row.total * 0.01, i, f"{int(row.total)} samples",
            va="center", color=MUTED, fontsize=8)
  names = {"artefact": "artefact samples", "control": "controls",
           "conflict": f"{rules.primed} and {rules.true} isolates\n"
                       "on one barcode"}
  ax.set_yticks(range(len(roles)), [names[r] for r in roles])
  ax.invert_yaxis()
  ax.set_xlabel("samples")
  ax.grid(axis="y", visible=False)
  labels = rules.figure_labels()
  present = [o for o in OUTCOMES if o in counts.columns and
             counts[o].sum() > 0]
  handles = [plt.Rectangle((0, 0), 1, 1, color=COLOURS[o]) for o in present]
  ax.legend(handles, [labels[o] for o in present], ncol=2,
            loc="lower center", bbox_to_anchor=(0.5, 1.0), fontsize=8)
  return fig


def primed_fraction_slopes(samples: pd.DataFrame, rules):
  """Fraction of reads with the primed residue at the site, without
  and with flucut: one line per sample, artefact samples and controls
  side by side."""
  column = f"fraction_{rules.primed}"
  labels = rules.figure_labels()
  fig, axes = plt.subplots(1, 2, figsize=(8, 4), sharey=True)
  for ax, role in zip(axes, ["artefact", "control"]):
    part = samples[samples.role == role]
    part = part.dropna(subset=[f"no_flucut_{column}", f"flucut_{column}"],
                       how="all")
    for _, r in part.iterrows():
      y = [r[f"no_flucut_{column}"], r[f"flucut_{column}"]]
      colour = COLOURS.get(r.outcome, MUTED)
      ax.plot([0, 1], y, color=colour, linewidth=1, alpha=0.55)
      ax.scatter([0, 1], y, color=colour, s=12, zorder=3,
                 edgecolor="white", linewidth=0.5)
    ax.axhline(0.5, color=MUTED, linewidth=0.8, linestyle=":")
    ax.set_xticks([0, 1], ["without flucut", "with flucut"])
    ax.set_xlim(-0.3, 1.3)
    ax.set_title(f"{role} samples (n = {len(part)})", fontsize=9,
                 color=INK)
    ax.grid(axis="x", visible=False)
  axes[0].set_ylabel(f"fraction of reads with {rules.codons[1]} "
                     f"({rules.primed}) at the site")
  axes[0].set_ylim(-0.03, 1.03)
  present = [o for o in OUTCOMES if o in set(samples.outcome)]
  handles = [plt.Line2D([0], [0], color=COLOURS[o], marker="o")
             for o in present]
  fig.legend(handles, [labels[o] for o in present], ncol=2,
             loc="lower center", bbox_to_anchor=(0.5, -0.14), fontsize=8)
  return fig


# flucut's categories, as in its reports (columns cat_<category>)
CLASS_KEYS = ["cat_terminal_5p", "cat_internal_5p", "cat_internal_3p",
              "cat_deletion", "cat_fragment", "cat_unplaced_amplicon",
              "cat_unplaced_fragment"]
CLASS_LABELS = {"cat_terminal_5p": "5' terminal",
                "cat_internal_5p": "internally primed (5′)",
                "cat_internal_3p": "internally primed (3′)",
                "cat_deletion": "internal deletion",
                "cat_fragment": "fragment",
                "cat_unplaced_amplicon": "unplaced amplicon",
                "cat_unplaced_fragment": "unplaced fragment"}


def _class_bars(ax, part: pd.DataFrame, shares: bool) -> None:
  """One stacked bar per sample, as shares of the reads written or as
    read counts."""
  values = part[CLASS_KEYS]
  if shares:
    values = values.div(part[CLASS_KEYS].sum(axis=1).replace(0, np.nan),
                        axis=0)
  x = np.arange(len(part))
  bottom = np.zeros(len(part))
  for k in CLASS_KEYS:
    ax.bar(x, values[k], bottom=bottom, color=CLASS_COLOURS[k[4:]],
           width=0.9, linewidth=0, label=CLASS_LABELS[k])
    bottom += values[k].fillna(0).values
  ax.set_xlim(-1, len(part))
  ax.set_xticks([])
  ax.grid(axis="x", visible=False)
  if shares:
    ax.set_ylim(0, 1)
    ax.set_ylabel("share of reads")
  else:
    ax.set_ylim(bottom=0)
    ax.set_ylabel("reads written")


def read_classes(classes: pd.DataFrame, samples: pd.DataFrame):
  """flucut's read classes per sample, as shares of the reads written
    and as read counts, sorted by the share of internally primed
    reads."""
  data = classes.merge(samples[["sample_id", "role"]], on="sample_id")
  roles = [r for r in ["artefact", "control"] if r in set(data.role)]
  fig, axes = plt.subplots(2 * len(roles), 1,
                           figsize=(9, 4.4 * len(roles)), squeeze=False)
  for i, role in enumerate(roles):
    part = data[data.role == role].copy()
    total = part[CLASS_KEYS].sum(axis=1).replace(0, np.nan)
    part = part.assign(_internal=part.internal / total) \
               .sort_values("_internal")
    top, below = axes[2 * i, 0], axes[2 * i + 1, 0]
    _class_bars(top, part, shares=True)
    _class_bars(below, part, shares=False)
    top.set_title(f"{role} samples (n = {len(part)}), sorted by the "
                  f"share of internally primed reads", fontsize=9,
                  color=INK)
  axes[0, 0].legend(ncol=4, loc="lower center",
                    bbox_to_anchor=(0.5, 1.12), fontsize=8)
  return fig


SOURCE_COLOURS = {"sheet": MUTED, "flucut": "#2a78d6",
                  "IRMA with flucut": "#008300"}


def subtype_counts(subtypes: pd.DataFrame):
  """How many samples each source names as each subtype."""
  sources = [s for s in SOURCE_COLOURS if s in subtypes]
  names = sorted({v for s in sources for v in subtypes[s] if v})
  x = np.arange(len(names))
  width = 0.8 / max(len(sources), 1)
  fig, ax = plt.subplots(figsize=(1.3 * len(names) + 2.0, 2.8))
  for i, source in enumerate(sources):
    counts = subtypes[source].value_counts()
    values = [int(counts.get(n, 0)) for n in names]
    shift = (i - (len(sources) - 1) / 2) * width
    ax.bar(x + shift, values, width=width, color=SOURCE_COLOURS[source],
           linewidth=0, label=source)
    for pos, value in zip(x + shift, values):
      if value:
        ax.annotate(str(value), (pos, value), ha="center",
                    va="bottom", fontsize=7, color=MUTED)
  ax.set_xticks(x)
  ax.set_xticklabels(names)
  ax.set_ylabel("samples")
  ax.grid(axis="x", visible=False)
  ax.margins(y=0.15)
  ax.legend(ncol=len(sources), loc="lower center",
            bbox_to_anchor=(0.5, 1.0), fontsize=8)
  return fig
