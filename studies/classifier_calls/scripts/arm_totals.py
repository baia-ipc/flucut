#!/usr/bin/env python3
"""Each arm as a whole, beside the per-sample changes.

Usage: arm_totals.py <calls dir> <out dir>

Writes into <out dir>:

  arm_totals.tsv    per pair and arm: samples, segments, segments VADR
                    passes, samples whose segments all pass, clades
                    called, polybasic and unreadable cleavage sites,
                    Nextclade QC good, FluMut markers found
  alert_totals.tsv  per pair and VADR alert: the segments raising it in
                    each arm
"""

import os
import sys

from call_tables import read_tsv, write_tsv

TOTAL_FIELDS = ["pair", "arm", "samples", "segments", "vadr_pass",
                "vadr_fail", "all_segments_pass", "clade_called",
                "polybasic", "site_unreadable", "qc_good", "markers",
                "markers_per_sample"]
# per sample: the count each sample adds to an arm's total
SAMPLE_COUNTS = {
    "all_segments_pass": lambda r: int(r["vadr_segments"])
    == int(r["vadr_pass"]),
    "clade_called": lambda r: r["clade"] not in ("", "none", "n/a"),
    "polybasic": lambda r: r["pathotype"] == "polybasic",
    "site_unreadable": lambda r: r["pathotype"] in ("unreadable", "no site"),
    "qc_good": lambda r: r["nextclade_qc"] == "good",
}


def arm_totals(samples, segments, markers):
  """[total rows], one per pair and arm"""
  found = {}
  for row in markers:
    found.setdefault((row["pair"], row["arm"], row["sample_key"]),
                     set()).add(row["marker"])
  totals = {}

  def entry(row):
    return totals.setdefault((row["pair"], row["arm"]), dict(
        pair=row["pair"], arm=row["arm"], samples=0, segments=0,
        vadr_pass=0, markers=0, **{name: 0 for name in SAMPLE_COUNTS}))

  for row in segments:
    total = entry(row)
    total["segments"] += 1
    total["vadr_pass"] += row["vadr"] == "PASS"
  for row in samples:
    total = entry(row)
    total["samples"] += 1
    for name, count in SAMPLE_COUNTS.items():
      total[name] += count(row)
    total["markers"] += len(found.get((row["pair"], row["arm"],
                                       row["sample_key"]), ()))
  for total in totals.values():
    total["vadr_fail"] = total["segments"] - total["vadr_pass"]
    total["markers_per_sample"] = round(
        total["markers"] / total["samples"], 1) if total["samples"] else 0
  return sorted(totals.values(), key=lambda r: (r["pair"], r["arm"]))


def alert_totals(segments):
  """(fields, rows): per pair and alert, the segments raising it in each
  arm"""
  counts = {}
  for row in segments:
    for alert in row["alerts"].split(","):
      if alert:
        key = (row["pair"], alert, row["arm"])
        counts[key] = counts.get(key, 0) + 1
  arms = {}
  for pair, _, arm in counts:
    arms.setdefault(pair, set()).add(arm)
  rows = []
  for pair in sorted(arms):
    for alert in sorted({a for p, a, _ in counts if p == pair}):
      row = dict(pair=pair, alert=alert)
      for arm in sorted(arms[pair]):
        row[f"segments_{arm}"] = counts.get((pair, alert, arm), 0)
      rows.append(row)
  fields = ["pair", "alert"] + sorted(
      {f"segments_{a}" for names in arms.values() for a in names})
  return fields, rows


def main(calls_dir, out_dir):
  samples = read_tsv(os.path.join(calls_dir, "calls_sample.tsv"))
  segments = read_tsv(os.path.join(calls_dir, "calls_segment.tsv"))
  markers = read_tsv(os.path.join(calls_dir, "calls_markers.tsv"))
  os.makedirs(out_dir, exist_ok=True)
  totals = arm_totals(samples, segments, markers)
  write_tsv(os.path.join(out_dir, "arm_totals.tsv"), TOTAL_FIELDS, totals)
  fields, rows = alert_totals(segments)
  write_tsv(os.path.join(out_dir, "alert_totals.tsv"), fields, rows)
  print(f"{out_dir}: {len(totals)} arms, {len(rows)} alert rows",
        file=sys.stderr)


if __name__ == "__main__":
  main(*sys.argv[1:3])
