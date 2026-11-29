"""Reading and writing the tab-separated tables of an evaluation.

Every table is written with its columns in the order they were built and
its rows already sorted by the caller, so that two runs of a step give
byte-identical files.
"""

import csv
import os


def read_tsv(path: str) -> list[dict]:
  """The rows of a tab-separated file with a header, as dicts."""
  with open(path, newline="") as f:
    return list(csv.DictReader(f, delimiter="\t"))


def write_tsv(path: str, rows: list[dict], columns=None) -> None:
  """Write <rows> to <path>; the columns are those of the first row
  unless given, and a row missing one gets an empty field."""
  if columns is None:
    columns = list(rows[0].keys()) if rows else []
  os.makedirs(os.path.dirname(path) or ".", exist_ok=True)
  tmp = path + ".tmp"
  with open(tmp, "w", newline="") as f:
    writer = csv.DictWriter(f, fieldnames=columns, delimiter="\t",
                            extrasaction="ignore", lineterminator="\n")
    writer.writeheader()
    for row in rows:
      writer.writerow({c: fmt(row.get(c, "")) for c in columns})
  os.replace(tmp, path)
  print(f"written: {path} ({len(rows)} rows)")


def fmt(value) -> str:
  """A value as it is written: booleans as yes/no, floats short."""
  if isinstance(value, bool):
    return "yes" if value else "no"
  if isinstance(value, float):
    return f"{value:.4f}".rstrip("0").rstrip(".") or "0"
  return "" if value is None else str(value)


def as_float(value, default=0.0) -> float:
  try:
    return float(value)
  except (TypeError, ValueError):
    return default


def as_int(value, default=0) -> int:
  try:
    return int(float(value))
  except (TypeError, ValueError):
    return default
