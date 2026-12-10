#!/usr/bin/env python3
"""Collect the per-sample comparisons into the tables of the run.

Usage:
  collect_tables.py [--site-segment <n> --site-anchor <peptide>]
After compare_sample.py. For each arm B, C, D (layout.py) compared with
A, writes in results/tables/, with the letter of the arm in the file
and column names (here b):
  samples_b.tsv     one line per sample: read classes, differences by
                    kind and by class (all segments), N in the amended
                    consensus, IRMA run time and memory of both arms, and
                    the codon after the site anchor in both arms (if
                    given: e.g. segment 4 and GLFGA, the codon after the
                    fusion peptide motif of the haemagglutinin)
  segments_b.tsv    one line per sample and segment (segments.tsv)
  differences_b.tsv every differing column (differences.tsv), with the
                    Benjamini-Hochberg q of the shift test over all
                    samples of the arm (shift_q, shift_beyond_noise;
                    attribution.py, correct_shifts)
  ranges_b.tsv      the differing columns merged into ranges of adjacent
                    positions of the same kind and class
"""

import json
import os
import re
import sys

import pandas as pd
from predictions_eval.flucut_names import (
  CT_DELETION, CT_INTERNAL_5P, CT_TERMINAL_5P, present_name)

import layout as arms
from attribution import correct_shifts
from compare_sample import CLASSES, KINDS
from irma_before_after.irma_output import IrmaRun
from site_codon import codons


def time_v(path):
  """Wall time (s), CPU time (user + system, s) and largest resident
  set (GB) of a /usr/bin/time -v log, and the load average written
  after it (arm B only)."""
  out = {"wall_s": None, "cpu_s": None, "max_rss_gb": None, "load": None}
  if not os.path.exists(path):
    return out
  text = open(path, errors="replace").read()
  m = re.search(r"Elapsed \(wall clock\) time.*: (?:(\d+):)?(\d+):([\d.]+)",
                text)
  if m:
    h, mi, s = m.groups()
    out["wall_s"] = round(int(h or 0) * 3600 + int(mi) * 60 + float(s))
  u = re.search(r"User time \(seconds\): ([\d.]+)", text)
  sy = re.search(r"System time \(seconds\): ([\d.]+)", text)
  if u and sy:
    out["cpu_s"] = round(float(u.group(1)) + float(sy.group(1)))
  r = re.search(r"Maximum resident set size \(kbytes\): (\d+)", text)
  if r:
    out["max_rss_gb"] = round(int(r.group(1)) / 1e6, 2)
  la = re.search(r"load average: ([\d.]+)", text)
  if la:
    out["load"] = float(la.group(1))
  return out


def ranges(diffs):
  """Adjacent differing columns of the same kind and class, merged."""
  rows = []
  keys = ["sample_id", "segment", "gene", "kind", "class"]
  for _, g in diffs.groupby(["sample_id", "segment"], sort=False):
    g = g.assign(p=g.pos_a.fillna(g.near_a))
    cur = None
    for _, r in g.iterrows():
      same = (cur is not None and all(cur[k] == r[k] for k in keys)
              and r.p - cur["to_a"] <= 1)
      if same:
        cur["to_a"] = r.p
        cur["columns"] += 1
        cur["depth_b_max"] = max(cur["depth_b_max"], r.depth_b)
        cur["support_b_max"] = max(cur["support_b_max"], r.support_b)
        cur["depth_a_min"] = min(cur["depth_a_min"], r.depth_a)
        if r.junction_distance != "":
          cur["junction_distance_min"] = min(
              cur["junction_distance_min"], float(r.junction_distance))
        continue
      if cur:
        rows.append(cur)
      cur = {**{k: r[k] for k in keys}, "from_a": r.p, "to_a": r.p,
             "columns": 1, "depth_a_min": r.depth_a,
             "depth_b_max": r.depth_b, "support_b_max": r.support_b,
             "junction_distance_min": (float(r.junction_distance)
                                       if r.junction_distance != ""
                                       else float("inf"))}
    if cur:
      rows.append(cur)
  out = pd.DataFrame(rows)
  if not out.empty:
    out["junction_distance_min"] = out.junction_distance_min.replace(
        float("inf"), pd.NA)
    for c in ("from_a", "to_a", "junction_distance_min"):
      out[c] = out[c].astype("Int64")
  return out


def read_classes(row):
  """The reads flucut wrote by class for arms A, B and D: full,
  internal, deletion and all others (other), and the share of the
  deletion reads."""
  path = f"{arms.flucut_dir('keep', row['sample_id'], row)}/" \
      "flucut_summary.json"
  with open(path) as f:
    written = {present_name(k): v for k, v in
               json.load(f)["all"]["written_by_category"].items()}
  named = {"full": CT_TERMINAL_5P, "internal": CT_INTERNAL_5P,
           "deletion": CT_DELETION}
  out = {k: written.get(c, 0) for k, c in named.items()}
  out["other"] = sum(v for k, v in written.items()
                     if k not in named.values())
  total = sum(out.values())
  return {"reads_written": total, **out,
          "deletion_share": round(out["deletion"] / total, 4)
          if total else ""}


def sample_row(s, sg, arm, site):
  """The line of a sample in the table of the samples of an arm."""
  sid = s["sample_id"]
  row = {"sample_id": sid, "subtype": s.get("subtype", ""),
         **read_classes(s)}
  row["segments_compared"] = int((sg.status == "compared").sum())
  row["segments_missing_b"] = int((sg.status == "missing in B").sum())
  # a segment missing in an arm has empty cells, read as text:
  # make the counts numeric before they are summed
  for k in KINDS + [f"class_{c}" for c in CLASSES] + ["n_a", "n_b"]:
    sg[k] = pd.to_numeric(sg[k], errors="coerce")
  for k in KINDS:
    row[k] = int(sg[k].fillna(0).sum())
  for c in CLASSES:
    row[f"class_{c}"] = int(sg[f"class_{c}"].fillna(0).sum())
  row["n_a"] = int(sg.n_a.sum())
  row["n_b"] = int(sg.n_b.sum())
  if site:
    for letter, run in (("a", IrmaRun(s["irma_a"])),
                        ("b", IrmaRun(arms.irma_dir(arm, sid)))):
      c = codons(run, *site)
      for k in ("plain", "amended", "depth"):
        row[f"site_codon_{k}_{letter}"] = c[k]
  ta = time_v(arms.irma_log("a", sid, s))
  tb = time_v(arms.irma_log(arm, sid))
  for k in ("wall_s", "cpu_s", "max_rss_gb"):
    row[f"irma_a_{k}"] = ta[k]
    row[f"irma_b_{k}"] = tb[k]
  row["load_after_b"] = tb["load"]
  return row


def collect(arm, samples, site):
  """Write the tables of an arm; the samples compared."""
  segs, diffs, rows = [], [], []
  for s in samples:
    base = arms.comparison_dir(arm, s["sample_id"])
    if not os.path.exists(f"{base}/segments.tsv"):
      continue
    sg = arms.read_arm_table(f"{base}/segments.tsv", arm,
                             empty_is_missing=False)
    for c in CLASSES:  # a class no column of the sample fell in
      if f"class_{c}" not in sg:
        sg[f"class_{c}"] = 0
    segs.append(sg)
    diffs.append(arms.read_arm_table(f"{base}/differences.tsv", arm,
                                     empty_is_missing=False))
    rows.append(sample_row(s, sg, arm, site))
  sfx = arms.suffix(arm)
  out = arms.tables_dir()
  names = {k: f"{out}/{k}{sfx}.tsv"
           for k in ("samples", "segments", "differences", "ranges")}
  if not rows:  # no sample of the arm compared: no tables
    return 0
  arms.write_arm_table(pd.DataFrame(rows), names["samples"], arm)
  arms.write_arm_table(pd.concat(segs), names["segments"], arm)
  d = correct_shifts(pd.concat(diffs, ignore_index=True))
  arms.write_arm_table(d, names["differences"], arm)
  for c in ("pos_a", "near_a", "depth_a", "depth_b", "support_b"):
    d[c] = pd.to_numeric(d[c], errors="coerce")
  arms.write_arm_table(ranges(d), names["ranges"], arm)
  print(f"arm {arm.upper()}: {len(rows)} samples, {len(d)} differing "
        f"columns")
  return len(rows)


def main():
  args = sys.argv[1:]
  site = None
  if args:
    if len(args) != 4 or args[0] != "--site-segment" \
        or args[2] != "--site-anchor":
      sys.exit(__doc__)
    site = (int(args[1]), args[3])
  os.makedirs(arms.tables_dir(), exist_ok=True)
  for arm in arms.ARMS:
    collect(arm, arms.samples(), site)


if __name__ == "__main__":
  main()
