#!/usr/bin/env python3
"""
Compare what DIPScan and flucut report about deletions in one sample.

Usage:
  compare_sample.py [options] <samples.tsv> <sample> <outdir>

Arguments:
  <samples.tsv>  The samples (work/samples.tsv of the evaluation): reads,
                 label (the sample's name in DIPScan's run), dipscan_dir
                 and flucut_dir.
  <sample>       The sample.
  <outdir>       Folder of its tables.

Options:
  -d --deletions <tsv>  Table of the simulated deletions, by genome.
  -h --help             Show this help message and exit.
  -V --version          Show the script version and exit.
  -v --verbose          Enable verbose logging.
  -q --quiet            Suppress log output.

Writes to <outdir>: segments.tsv (per segment, what each tool reports),
junction_reads.tsv (reads by their alignment in DIPScan's BAM and their
flucut class) and flucut_read_classes.tsv (per read file, primers found
and classes).
"""

import os
from collections import Counter

import pandas as pd
from docopt import docopt
from loguru import logger

import dipscan_outputs as dipscan
import flucut_outputs as flucut
from cli import set_logger
from segment_table import segment_table
from truth import deletion_of, sample_row

STATES = ("deletion junction", "other junction", "no junction",
     "not aligned")


def group_name(path: str) -> str:
  name = os.path.basename(path)
  for suffix in (".gz", ".fastq", ".fq"):
    name = name.removesuffix(suffix)
  return name


def read_state(ref: str, junction: str, wanted) -> str:
  if not ref:
    return "not aligned"
  if junction and wanted(ref, junction):
    return "deletion junction"
  if junction:
    first, last = (int(x) for x in junction.split("-"))
    if last - first + 1 >= dipscan.MIN_DELETION:
      return "other junction"
  return "no junction"


def cross_reads(states: dict, flucut_dir: str, groups: list[str],
        wanted) -> tuple[Counter, Counter]:
  """Count the records of the flucut class files by (state of the read
    in DIPScan's BAM, flucut class), and the deletion records by
    (reference, junction)."""
  known = {name for name, _ in states}
  table, deletions = Counter(), Counter()
  for mate, group in enumerate(groups, start=1):
    for name, cls, _ in flucut.read_classes(flucut_dir, group):
      name = flucut.original_name(name, known)
      ref, junction = states.get((name, mate), ("", ""))
      table[(read_state(ref, junction, wanted), cls)] += 1
      if cls == "deletion":
        deletions[(ref, junction)] += 1
  return table, deletions


def class_table(flucut_dir: str) -> pd.DataFrame:
  table = flucut.summary_table(flucut_dir)
  for group in ("internal", "other"):
    table["out_" + group] = sum(table["out_" + c]
                                for c in flucut.CATEGORIES[group])
  columns = ["output", "reads_in", "reads_out", "both_ends", "one_end",
       "no_end", "out_terminal_5p", "out_internal", "out_deletion",
       "out_other"]
  return table[columns].rename(columns={"output": "read_file"})


def compare_sample(samples: str, sample: str, outdir: str,
                   deletions_path: str | None) -> None:
  row = sample_row(samples, sample)
  name, dipscan_dir, flucut_dir = (row["label"], row["dipscan_dir"],
                                   row["flucut_dir"])
  os.makedirs(outdir, exist_ok=True)
  deletion = (deletion_of(deletions_path, row["genome"])
              if deletions_path else None)
  selected = dipscan.breakpoints(dipscan_dir, name, "selected")
  chosen = set(zip(selected["Segment"], selected["Positions"]))

  def wanted(ref: str, positions: str) -> bool:
    """The junction compared: the simulated one, else a selected one."""
    if deletion is None:
      return (ref, positions) in chosen
    return deletion.matches(ref, positions)

  logger.info("reading the alignments of DIPScan")
  states = dipscan.read_states(dipscan_dir, name, row["reads_1"],
                               row["reads_2"])
  logger.info("reading the read classes of flucut")
  groups = [group_name(row["reads_1"]), group_name(row["reads_2"])]
  table, deletion_reads = cross_reads(states, flucut_dir, groups, wanted)

  def write(frame: pd.DataFrame, file: str) -> None:
    frame.to_csv(os.path.join(outdir, file), sep="\t", index=False)

  summary = flucut.summary_json(flucut_dir)
  write(segment_table(sample, name, dipscan_dir, summary, deletion_reads,
                      deletion, row["delvg_read_share"]), "segments.tsv")
  cross = pd.DataFrame(
    [[table[(state, cls)] for cls in flucut.CLASSES] for state in STATES],
    index=pd.Index(STATES, name="alignment_in_dipscan_bam"),
    columns=list(flucut.CLASSES))
  write(cross.reset_index(), "junction_reads.tsv")
  write(class_table(flucut_dir), "flucut_read_classes.tsv")


if __name__ == "__main__":
  args = docopt(__doc__, version="compare_sample.py 1.0")
  set_logger(args["--verbose"], args["--quiet"])
  compare_sample(args["<samples.tsv>"], args["<sample>"], args["<outdir>"],
                 args["--deletions"])
