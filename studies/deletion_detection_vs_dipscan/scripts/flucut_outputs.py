"""Reading the outputs of flucut: summary tables, JSON and read classes."""

import glob
import json
import os
import re
from collections.abc import Iterator

import pandas as pd
from predictions_eval.flucut_names import (
  CT_DELETION, CT_FRAGMENT, CT_INTERNAL_3P, CT_INTERNAL_5P,
  CT_TERMINAL_5P, CT_UNPLACED, CT_VALUES, DELETION, SEGMENT_INTERNAL_SHARES,
  STORED_NAMES, present_name)

from studylib.sequences import fastq_pairs

# the classes of the comparison, and the categories of flucut's
# --by-category files in each: "internal" holds the reads internally
# primed at either end, "other" the reads placed on a segment without a
# primer at their start (fragment) and the reads on no segment
# (unplaced_amplicon, unplaced_fragment)
CLASSES = ("full", "internal", "deletion", "other")
CATEGORIES = {"full": (CT_TERMINAL_5P,),
              "internal": (CT_INTERNAL_5P, CT_INTERNAL_3P),
              "deletion": (CT_DELETION,),
              "other": (CT_FRAGMENT, *CT_UNPLACED)}


def summary_table(outdir: str) -> pd.DataFrame:
  """summary.tsv, with the columns out_<category> of every category;
    those of outputs written with other spellings are translated
    (STORED_NAMES) and a category they lack counts 0."""
  table = pd.read_csv(os.path.join(outdir, "summary.tsv"), sep="\t")
  table = table.rename(columns={
    "out_" + old: "out_" + new for old, new in STORED_NAMES.items()})
  for category in CT_VALUES:
    if "out_" + category not in table:
      table["out_" + category] = 0
  return table


def category_names(category: str) -> list[str]:
  """The names under which the files of a category can be: its own and
    those of outputs written with other spellings (STORED_NAMES)."""
  return [category] + [old for old, new in STORED_NAMES.items()
                       if new == category]


def summary_json(outdir: str) -> dict:
  with open(os.path.join(outdir, "flucut_summary.json")) as handle:
    return json.load(handle)


def segments(summary: dict) -> pd.DataFrame:
  """Per segment, all read files together: depth and the shares of the
    depth from internally primed reads and from deletion reads."""
  rows = summary["all"]["sample"]["segments"]
  table = []
  for row in rows:
    row = {present_name(k): v for k, v in row.items()}
    table.append({
      "reference": row["reference"], "length": row["length"],
      "mean_depth": row["mean_depth"],
      "internal": sum(row.get(k, 0) for k in SEGMENT_INTERNAL_SHARES),
      "deletion": row["deletion"]})
  return pd.DataFrame(table)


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
    depth = cov["depth"].get(DELETION, [])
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
    paths = sorted(p for category in CATEGORIES[cls]
                   for name in category_names(category)
                   for p in glob.glob(
                     os.path.join(outdir, f"{group}.{name}.fastq.gz")))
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
