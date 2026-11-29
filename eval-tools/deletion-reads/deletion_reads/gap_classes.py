# (c) 2026 Giorgio Gonnella
"""The classes of deletion length of the junction tables."""

CLASSES = [(15, 30), (30, 50), (50, 80), (80, 100), (100, 250),
           (250, 10**9)]


def label(lo, hi):
  return f"{lo}-{hi - 1}" if hi < 10**9 else f">={lo}"


def class_of(gap):
  """The label of the class of a deletion of `gap` bases, or None."""
  for lo, hi in CLASSES:
    if lo <= gap < hi:
      return label(lo, hi)
  return None


def labels():
  return [label(lo, hi) for lo, hi in CLASSES]
