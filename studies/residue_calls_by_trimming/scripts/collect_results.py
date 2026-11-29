"""Collect the per-sample results into tables: the call at the site with
and without flucut and the outcome of each sample, flucut's read
classes, the subtype of each sample, the post-hoc coverage of the
gene and how long each step took.

Usage: collect_results.py <summary-dir>
Output: samples.tsv, site_calls.tsv, flucut_classes.tsv, subtypes.tsv,
        ha_coverage.tsv.gz, coverage_agreement.tsv, progress.tsv
"""

import os
import sys

import pandas as pd

import study_context as ctx
from outcomes import Rules
from posthoc_coverage import coverage_agreement, ha_coverage
from progress import progress_table
from sample_inputs import (collect_site, read_classes, read_manifest,
                           sample_table)
from site_outcomes import left_out, outcomes, remarks
from subtypes import subtype_table


def warn(text):
  print(f"collect_results: {text}", file=sys.stderr)


def rules():
  return Rules.from_settings(ctx.residues(), ctx.codons(),
                             ctx.settings()["thresholds"])


def named_subtypes():
  """the subtypes flucut names, from the resource flucut_subtypes"""
  path = ctx.resource("flucut_subtypes")
  try:
    return pd.read_csv(path, sep="\t", keep_default_na=False)
  except (ValueError, FileNotFoundError, pd.errors.EmptyDataError):
    warn("no flucut_subtypes table: the subtypes of flucut are left out "
         "of the report")
    return pd.DataFrame(columns=["sample_id", "subtype"])


def sample_outcomes(table, rows, r):
  """table with the outcome, reason and remarks of each sample"""
  s = ctx.settings()
  calls = outcomes(table, rows, r)
  table["outcome"] = [c[0] for c in calls]
  table["reason"] = [c[1] for c in calls]
  table["remarks"] = table.apply(
      lambda row: remarks(row, r, s["thresholds"],
                          s.get("remarks_by_note") or {},
                          s.get("remarks_by_reads_source") or {}), axis=1)
  return table


def collect_results(outdir):
  ds = ctx.dataset()
  rows = {s["sample"]: s for s in ds.samples}
  r = rules()
  manifest = read_manifest(ctx.resource("sample_sheet_manifest", True))
  samples = sample_table(manifest, rows)
  long, wide = collect_site(samples, rows, r)
  table = samples.merge(wide, on="sample_id", how="left")
  stopped = left_out(table, rows)
  if stopped:
    warn(f"{len(stopped)} samples left out, a step is missing: "
         + ", ".join(sorted(stopped)))
  table = table[~table.sample_id.isin(stopped)].reset_index(drop=True)
  table = sample_outcomes(table, rows, r)
  os.makedirs(outdir, exist_ok=True)
  write = lambda df, name: df.to_csv(  # noqa: E731
      os.path.join(outdir, name), sep="\t", index=False)
  write(table, "samples.tsv")
  write(progress_table(table, rows), "progress.tsv")
  write(long, "site_calls.tsv")
  ids = list(samples.sample_id)
  write(read_classes(samples, rows), "flucut_classes.tsv")
  write(subtype_table(table, rows, named_subtypes()), "subtypes.tsv")
  ha_coverage(ids, rows).to_csv(os.path.join(outdir, "ha_coverage.tsv.gz"),
                                sep="\t", index=False)
  write(coverage_agreement(ids, rows), "coverage_agreement.tsv")
  print(f"{len(table)} samples: {table.outcome.value_counts().to_dict()}",
        file=sys.stderr)


if __name__ == "__main__":
  collect_results(sys.argv[1])
