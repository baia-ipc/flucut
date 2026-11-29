"""Colours and matplotlib settings of the figures."""

import os

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
from matplotlib.colors import LinearSegmentedColormap  # noqa: E402

INK, MUTED, GRID = "#0b0b0b", "#52514e", "#e4e3df"
plt.rcParams.update({
  "font.size": 9, "axes.edgecolor": MUTED, "axes.labelcolor": INK,
  "xtick.color": MUTED, "ytick.color": MUTED, "axes.spines.top": False,
  "axes.spines.right": False, "axes.grid": True, "grid.color": GRID,
  "grid.linewidth": 0.6, "axes.axisbelow": True, "legend.frameon": False,
  "figure.dpi": 150, "savefig.bbox": "tight", "pdf.fonttype": 42})

# the read classes of flucut, as in its reports
READ_CLASSES = {"full": "#0a72f5", "internal": "#c98500",
        "deletion": "#7a5195", "other": "#b9b8b2"}
# one colour for each tool and for the simulated truth
DIPSCAN = "#f84a2a"
FLUCUT = READ_CLASSES["deletion"]
TRUTH = INK
BAD = "#d03b3b"


def ramp(colour: str) -> LinearSegmentedColormap:
  """White to <colour>, for counts."""
  return LinearSegmentedColormap.from_list("ramp", ["#ffffff", colour])


def save_figure(fig, folder, name, dpi=130):
  """Write <name>.pdf and <name>.png (dpi); return the PNG path."""
  os.makedirs(folder, exist_ok=True)
  fig.savefig(os.path.join(folder, f"{name}.pdf"))
  png = os.path.join(folder, f"{name}.png")
  fig.savefig(png, dpi=dpi)
  plt.close(fig)
  return png
