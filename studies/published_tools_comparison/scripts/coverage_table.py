#!/usr/bin/env python3
"""Which markers of flucut each tool is compared on.

Usage: coverage_table.py <settings.yaml> <results dir>

Reads the markers of <results dir>/flucut_marker_calls.tsv and the
settings (markers, truncation_markers, cleavage) and writes
<results dir>/coverage.tsv: one row per marker of flucut (and the
cleavage site), and for each tool the position it is read at, the check it
is read against, or "-" when the tool is not compared on it.
"""

import os
import sys

from study_common import load_settings, read_rows, write_rows

FIELDS = ["marker", "flumut", "nextclade", "avian_flu_script"]


def marker_names(path, settings):
  names = {r["marker"] for r in read_rows(path)}
  return sorted(names) + [settings["cleavage"]["marker"]]


def coverage_row(name, settings):
  row = {"marker": name, "flumut": "-", "nextclade": "-",
         "avian_flu_script": "-"}
  config = settings["markers"].get(name, {})
  if "flumut" in config:
    row["flumut"] = "position " + ", ".join(config["flumut"])
  if "nextclade" in config:
    c = config["nextclade"]
    row["nextclade"] = "residues {} of {}".format(
        ", ".join(map(str, c["residues"])), c["gene"])
  rule = settings["truncation_markers"].get(name)
  if rule:
    row["flumut"] = f"truncation check of {rule['protein']}"
  if name == settings["cleavage"]["marker"]:
    row["nextclade"] = "polybasic flag"
    row["avian_flu_script"] = "furin site call"
  return row


def main(argv):
  settings_path, results = argv
  settings = load_settings(settings_path)
  names = marker_names(os.path.join(results, "flucut_marker_calls.tsv"),
                       settings)
  write_rows(os.path.join(results, "coverage.tsv"), FIELDS,
             [coverage_row(n, settings) for n in names])


if __name__ == "__main__":
  main(sys.argv[1:])
