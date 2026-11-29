"""Colours and matplotlib settings of the figures."""

import os

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402

INK, MUTED, GRID = "#0b0b0b", "#52514e", "#e4e3df"
plt.rcParams.update({
    "font.size": 9, "axes.edgecolor": MUTED, "axes.labelcolor": INK,
    "xtick.color": MUTED, "ytick.color": MUTED, "axes.spines.top": False,
    "axes.spines.right": False, "axes.grid": True, "grid.color": GRID,
    "grid.linewidth": 0.6, "axes.axisbelow": True, "legend.frameon": False,
    "figure.dpi": 150, "savefig.bbox": "tight", "pdf.fonttype": 42})

COLOURS = {"a": "#0a72f5", "b": "#f84a2a", "c": "#1b9e77",
           "d": "#d6336c", "deletion": "#7a5195",
           "junction": "#c98500", "muted": MUTED}
CLASS_COLOURS = {"subtype": "#0f8b8d", "coverage": "#8a8985",
                 "threshold": "#0ca30c",
                 "breakpoint": "#c98500", "di_assembled": "#7a5195",
                 "majority": "#d03b3b",
                 "end_extended": "#03215a"}


def save_figure(fig, folder, name, dpi=130):
  """Write <name>.pdf and <name>.png (dpi); return the PNG path."""
  os.makedirs(folder, exist_ok=True)
  fig.savefig(os.path.join(folder, f"{name}.pdf"))
  png = os.path.join(folder, f"{name}.png")
  fig.savefig(png, dpi=dpi)
  plt.close(fig)
  return png

# how the classes of attribution.py are named in the figures
CLASS_LABELS = {"subtype": "other subtype assembled",
                "coverage": "low depth",
                "threshold": "mixed-base call changed",
                "breakpoint": "junction misalignment in A",
                "di_assembled": "DI genome assembled",
                "majority": "base changed",
                "end_extended": "segment end extended"}


def labelled(colours):
  """{class: colour} -> {label: colour}."""
  return {CLASS_LABELS.get(k, k): v for k, v in colours.items()}
