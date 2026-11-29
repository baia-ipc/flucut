"""Which steps of each sample are done and how long they took: the
progress table of the report. A step is done when its output exists;
its cell is "✓" and the time taken, if its log has one."""

import os

import pandas as pd

import study_context as ctx
from step_times import batch_events, fmt, wall_seconds

STEPS = list(ctx.STEP_LOGS)


def step_outputs(row):
  """The output each step of a sample leaves (row: its dataset row)."""
  return {"flucut": ctx.flucut_summary_path(row),
          "IRMA wo flucut": row["irma_untrimmed_dir"],
          "IRMA with flucut": row["irma_dir"],
          "classifier": ctx.classifier_summary_path(row),
          "predictions": ctx.predictions_summary_path(row),
          "site analysis": ctx.site_table_path(row),
          "whole genome": os.path.join(ctx.consensus_dir(row),
                                       "segments.tsv")}


def missing_steps(row):
  """The steps of a sample whose output does not exist."""
  return [s for s, path in step_outputs(row).items()
          if not os.path.exists(path)]


def progress_table(samples, rows):
  """One row per sample (the table of the samples and its dataset
  <rows>, by sample), one column per step: '✓ <time>' where done."""
  if not len(samples):
    return pd.DataFrame()
  starts, ends = batch_events(ctx.logs_root(next(iter(rows.values()))))
  out = []
  for _, s in samples.iterrows():
    row = rows[s.sample_id]
    line = {"run": s.run, "barcode": s.barcode, "role": s.role}
    for step, path in step_outputs(row).items():
      reused = step == "IRMA wo flucut" and s.baseline_reused == "yes"
      if not (reused or os.path.exists(path)):
        line[step] = ""
        continue
      key = (s.sample_id, ctx.STEP_LOGS[step])
      secs = wall_seconds(ctx.log_path(row, step))
      if secs is None and key in starts and key in ends and \
          ends[key] >= starts[key]:
        secs = (ends[key] - starts[key]).total_seconds()
      line[step] = "✓" + (f" {fmt(secs)}" if secs else "")
    out.append(line)
  return pd.DataFrame(out)
