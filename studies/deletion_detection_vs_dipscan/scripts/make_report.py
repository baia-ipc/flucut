#!/usr/bin/env python3
"""
Build the report: one HTML file with the figures embedded, and the
figures as PDF and PNG beside it.

Usage:
  make_report.py [options] <samples.tsv> <deletions.tsv> <results>

Arguments:
  <samples.tsv>    The samples (work/samples.tsv of the evaluation).
  <deletions.tsv>  The simulated deletions, by genome.
  <results>        The results folder: subsets/, depths/, tools.tsv;
                   the report goes to <results>/report/.

Options:
  -d --description <text>  The description of the dataset [default: ].
  -h --help                Show this help message and exit.
  -V --version             Show the script version and exit.

The sections whose tables do not exist are left out. Run
summarise_subset.py, compare_subsets.py and plot_depth.py first.
"""

import os

from docopt import docopt

import report_methods as rm
import report_sections as rs
from report_data import load, main_dataset, simulated
from report_html import page
from report_stats import stats


def make_report(samples: str, deletions: str, results: str,
                description: str) -> None:
  data = load(samples, results, deletions, description)
  report = os.path.join(results, "report")
  figures = os.path.join(report, "figures")
  all_stats = stats(data)
  shown = {n: all_stats[n] for n in main_dataset(data)}
  sections = []
  if simulated(data):
    sections = [
      ("detected", "Deletion detected", rs.detection(data, figures)),
      ("position", "Position of the deletion",
       rs.positions(data, figures)),
      ("share", "Share of deletion genomes", rs.shares(data, figures)),
      ("reads", "The same reads?", rs.agreement(data, figures)),
      ("primers", "flucut's primers", rs.primers(data, figures, shown)),
      ("depth", "Depth along the segment", rs.depth(data)),
    ]
  if data["depths"] is not None:
    sections.append(("depths", "Effect of the number of reads",
                     rs.depth_effect(data, figures, all_stats)))
  sections += [
    ("datasets", "The samples", rs.datasets(data)),
    ("methods", "Methods", rm.methods(results)),
  ]
  done = sum(len(t) for t in data["datasets"].values())
  subtitle = (f"Deletion genomes in simulated Illumina reads of influenza: "
              f"what DIPScan and flucut report; {done} of "
              f"{len(data['samples'])} samples compared.")
  top = rs.top(shown) if shown else ""
  html = page("flucut and DIPScan", subtitle, top, sections)
  out = os.path.join(report, "deletion_detection_report.html")
  with open(out, "w") as handle:
    handle.write(html)
  print(out)


if __name__ == "__main__":
  args = docopt(__doc__, version="make_report.py 1.0")
  make_report(args["<samples.tsv>"], args["<deletions.tsv>"],
              args["<results>"], args["--description"])
