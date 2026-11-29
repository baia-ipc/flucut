"""Collect the genome-wide comparison of the consensus sequences of
every sample (the consensus/ tables of sample-runner's whole-genome
step) into the tables over the samples.

Usage: collect_consensus.py <summary-dir>
Output: consensus_{changes,by_sample,by_segment,segments,markers,
        marker_summary,marker_reads,provenance}.tsv, marker_table.tsv
"""

import os
import sys

import pandas as pd

import consensus_summary as cs
import study_context as ctx
from sample_runner import coding
from sample_runner import markers as mk


def warn(text):
  print(f"collect_consensus: {text}", file=sys.stderr)


def write(df, outdir, name, sort):
  """Sorted by the given columns, so that two runs give the same
  file."""
  if len(df) and all(c in df.columns for c in sort):
    df = df.sort_values(sort, ignore_index=True, kind="stable")
  path = os.path.join(outdir, f"{name}.tsv")
  df.to_csv(path, sep="\t", index=False)
  print(f"{len(df)} rows in {path}", file=sys.stderr)


def reference_set(samples, rows):
  """the reference file of the classifier's mapping, from the first
  sample with a summary"""
  for sid in samples:
    path = ctx.classifier_summary_path(rows[sid])
    if os.path.exists(path):
      return coding.chosen_references(path)[0]
  return ""


def collect(outdir):
  ds = ctx.dataset()
  rows = {s["sample"]: s for s in ds.samples}
  samples = list(rows)
  os.makedirs(outdir, exist_ok=True)
  tables = {n: cs.read_sample_tables(samples, rows, n)
            for n in ("changes", "segments", "markers", "marker_reads")}
  changes, segments, markers = (tables[n] for n in
                                ("changes", "segments", "markers"))
  if not len(segments):
    warn("no sample has been compared yet")
    return
  commit = (ds.meta.get("pipeline") or {}).get("markers_commit", "HEAD")
  table = mk.load_table(ctx.repository(), commit)
  write(changes, outdir, "consensus_changes",
        ["pair", "sample_id", "segment", "pos_after", "pos_before"])
  write(cs.by_sample(changes, segments, markers), outdir,
        "consensus_by_sample", ["pair", "sample_id"])
  write(cs.by_segment(changes, segments), outdir, "consensus_by_segment",
        ["pair", "segment"])
  write(segments, outdir, "consensus_segments",
        ["pair", "sample_id", "segment"])
  write(cs.mark_readable(markers), outdir, "consensus_markers",
        ["pair", "sample_id", "marker"])
  write(cs.marker_summary(markers), outdir, "consensus_marker_summary",
        ["pair", "segment", "marker"])
  write(tables["marker_reads"], outdir, "consensus_marker_reads",
        ["sample_id", "run", "marker"])
  write(pd.DataFrame(table), outdir, "marker_table", ["segment", "marker"])
  write(cs.provenance(changes, segments, table,
                      reference_set(samples, rows), len(samples)),
        outdir, "consensus_provenance", [])


if __name__ == "__main__":
  collect(sys.argv[1])
