"""Reading the outputs of flucut: summary tables, JSON and read classes."""

import glob
import json
import os
import re
from collections.abc import Iterator

import pandas as pd

from studylib.sequences import fastq_pairs

# the classes of the comparison, and the categories of flucut's
# --by-category files in each: "internal" holds the reads internally
# primed at either end, "other" the reads placed on a segment without a
# primer at their start (fragment) and the reads on no segment
# (unplaced_amplicon, unplaced_fragment)
CLASSES = ("full", "internal", "deletion", "other")
CATEGORIES = {"full": ("full",), "internal": ("internal_5p", "internal_3p"),
       "deletion": ("deletion",),
       "other": ("fragment", "unplaced_amplicon", "unplaced_fragment")}


def summary_table(outdir: str) -> pd.DataFrame:
  return pd.read_csv(os.path.join(outdir, "summary.tsv"), sep="\t")


def summary_json(outdir: str) -> dict:
  with open(os.path.join(outdir, "flucut_summary.json")) as handle:
    return json.load(handle)


def segments(summary: dict) -> pd.DataFrame:
  """Per segment, all read files together: depth and the shares of the
    depth from internally primed reads and from deletion reads."""
  rows = summary["all"]["sample"]["segments"]
  keys = ("reference", "length", "mean_depth", "internal_5p", "deletion")
  return pd.DataFrame([{k: row[k] for k in keys} for row in rows]).rename(
      columns={"internal_5p": "internal"})


def deletion_gap(summary: dict, reference: str) -> str:
  """The gap between the two flanks in the depth of the deletion reads
    of a segment: "from-to" (1-based positions of the first and last bin
    of the gap; the report has 200 bins per segment, so a bound is known
    to within one bin), or "" without deletion reads. The flanks are the
    bins with at least half the highest depth, so that a few deletion
    reads elsewhere on the segment do not move the gap; with several
    gaps, the widest is given."""
  for cov in summary["all"]["coverage"]:
    if cov["reference"] != reference:
      continue
    depth = cov["depth"].get("deletion", [])
    starts = cov["positions"]
    if not depth or max(depth) == 0:
      return ""
    flank = [i for i, d in enumerate(depth) if d >= max(depth) / 2]
    gaps = [(b - a, a, b) for a, b in zip(flank, flank[1:]) if b - a > 1]
    if not gaps:
      return ""
    _, before, after = max(gaps)
    return f"{starts[before + 1] + 1}-{starts[after]}"
  return ""


def bin_width(summary: dict, reference: str) -> int:
  for cov in summary["all"]["coverage"]:
    if cov["reference"] == reference:
      return cov["positions"][1] - cov["positions"][0]
  return 0


def read_classes(outdir: str, group: str) -> Iterator[tuple[str, str, int]]:
  """Yield (read name, class, number of primers found) of each record
    of the category files of an input group. The parts of a read which
    flucut split are named <read>_<k> or <read>_j<k>."""
  for cls in CLASSES:
    paths = sorted(p for category in CATEGORIES[cls] for p in glob.glob(
      os.path.join(outdir, f"{group}.{category}.fastq.gz")))
    for path in paths:
      for title, _ in fastq_pairs(path):
        fields = title.split("\t")
        primers = sum(f.startswith(("fl:", "fr:")) for f in fields)
        yield fields[0].split()[0], cls, primers


def original_name(name: str, known: set[str]) -> str:
  """The name of the input read of a record (a part of a split read
    carries a suffix _<k>, a flank of a deletion read cut at its junction
    _j<k>)."""
  if name in known:
    return name
  return re.sub(r"(?:_\d+)?(?:_j\d+)?$", "", name)
