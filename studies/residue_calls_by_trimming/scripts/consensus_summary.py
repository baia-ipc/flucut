"""The per-sample tables of the genome-wide comparison, collected.

Reads consensus/ of every sample (the directory beside its flucut_dir)
and builds the tables over the samples. Those are the tables of
sample_runner.consensus_tables (eval-tools/sample-runner); this module
reads the sample tables through the dataset and adds:

  consensus_provenance.tsv what produced the numbers
"""

import os
import subprocess
from datetime import date

import pandas as pd

import study_context as ctx
from sample_runner.consensus_tables import (  # noqa: F401
    by_sample, by_segment, mark_readable, marker_summary, numbers)

PAIRS = ["trimming", "deletion_reads"]
PAIR_TEXT = {"trimming": "raw reads against the reads of flucut",
             "deletion_reads": "all reads against the full templates only"}


def read_sample_tables(samples, rows, name):
  """One table of every sample that has it, in the order of the sample
  list; <rows>: the dataset row of each sample."""
  frames = []
  for sid in samples:
    path = os.path.join(ctx.consensus_dir(rows[sid]), f"{name}.tsv")
    if os.path.exists(path):
      frame = pd.read_csv(path, sep="\t", dtype={"sample_id": str},
                          keep_default_na=False)
      if len(frame):
        frames.append(frame)
  if not frames:
    return pd.DataFrame()
  return numbers(pd.concat(frames, ignore_index=True))


def provenance(changes, segments, markers_table, reference_set,
               n_samples):
  """What produced these numbers, written beside them."""
  done = ctx.dataset().meta.get("processed_with") or {}
  commit = (ctx.dataset().meta.get("pipeline") or {}).get(
      "markers_commit", "HEAD")
  head = subprocess.run(
      ["git", "-C", ctx.repository(), "rev-parse", "HEAD"],
      capture_output=True, text=True).stdout.strip()
  references = sorted(set(segments.get("reference", pd.Series(dtype=str)))
                      - {""})
  rows = [
      ("built", str(date.today())),
      ("consensus pairs", "; ".join(f"{p}: {PAIR_TEXT[p]}" for p in PAIRS)),
      ("flucut commit of the trimmed reads", done.get("flucut_commit", "")),
      ("marker table", f"metadata/markers.yaml of the repository at "
                       f"{commit} ({len(markers_table)} markers)"),
      ("that repository now at", head),
      ("full templates from", "the irma_full_templates_dir of the dataset"),
      ("IRMA thresholds", "MIN_CONS_SUPPORT 50, MIN_AMBIG 0.20 "
                          "(module FLU-minion)"),
      ("reference set", reference_set),
      ("references the residues are counted on",
       f"{len(references)} of its records, the one flucut chose for each "
       f"segment of each sample"),
      ("samples compared", str(n_samples)),
      ("samples with a changed position",
       str(changes.sample_id.nunique() if len(changes) else 0)),
      ("changed positions", str(len(changes)))]
  return pd.DataFrame(rows, columns=["item", "value"])
