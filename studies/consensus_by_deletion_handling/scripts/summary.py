#!/usr/bin/env python3
"""The measured quantities of a run, from its tables: results/summary.tsv,
one line per quantity (section, arm, group, item, value).

Usage:
  summary.py
After the step tables (and, for simulated samples, truth).

Sections:
  arms       each arm against A: samples and segments compared, columns
             by class and by kind, samples with a base changed, N added,
             shifts beyond noise
  judge      the differences between A and C where B and D agree with
             each other and have the depth, by class: with A or with C
  frames     the main reading frame of each segment by arm, and the
             segments whose frame is full in A and not in the arm, or
             the reverse (by gene)
  correction arm E: columns changed and flagged, and how B and D judge
             the changed columns (variants E and E-all)
  signature  the columns of A's bases tested for the junction signature,
             and those that fit it (all classes but threshold)
"""

import os

import pandas as pd

from studylib.tables import read_frame
from layout import ARMS, read_arm_table, tables_dir


def read(name, **kw):
  path = f"{tables_dir()}/{name}"
  if not os.path.exists(path):
    return None
  return read_frame(path, **kw)


def arm_rows(arm):
  t = tables_dir()
  path = f"{t}/differences_{arm}.tsv"
  if not os.path.exists(path):
    return []
  d = read_arm_table(path, arm, low_memory=False)
  seg = read_arm_table(f"{t}/segments_{arm}.tsv", arm)
  A = arm.upper()
  rows = [("samples compared", "", seg.sample_id.nunique()),
          ("segments compared", "", int((seg.status == "compared").sum())),
          ("differing columns", "", len(d))]
  for cls, n in sorted(d["class"].value_counts().items()):
    rows.append(("columns by class", cls, int(n)))
  for kind, n in sorted(d.kind.value_counts().items()):
    rows.append(("columns by kind", kind, int(n)))
  base = d[(d["class"] == "majority") & (d.kind != "plain_only")]
  rows.append(("samples with a base changed (class majority)", "",
               base.sample_id.nunique()))
  comp = seg[seg.status == "compared"]
  added = pd.to_numeric(comp.n_b) - pd.to_numeric(comp.n_a)
  rows.append(("N added in the arm (amended consensus)", "",
               int(added.sum())))
  rows.append(("positions compared", "",
               int(pd.to_numeric(comp.length_a).sum())))
  noise = d.shift_beyond_noise.fillna("").astype(str)
  fam = d[noise != ""]
  rows.append(("shifts tested (substitutions, mixed-base changes)", "",
               len(fam)))
  rows.append(("shifts beyond noise", "",
               int((noise == "True").sum())))
  return [("arms", A, g, i, v) for i, g, v in rows]


def judge_rows():
  t = read("judge_a_c.tsv")
  if t is None or t.empty:
    return []
  key = ["sample_id", "gene", "class", "kind", "pos_a", "columns", "a", "c"]
  b = t[t.judge == "B"].set_index(key).verdict
  d = t[t.judge == "D"].set_index(key).verdict
  j = pd.DataFrame({"b": b, "d": d}).reset_index()
  rows = [("judge", "C", "", "differences between A and C", len(j))]
  agree = j[(j.b == j.d) & j.b.isin(["A", "C"])]
  for cls in sorted(j["class"].unique()):
    a = agree[agree["class"] == cls]
    for side in ("A", "C"):
      rows.append(("judge", "C", cls, f"B and D side with {side}",
                   int((a.b == side).sum())))
    rows.append(("judge", "C", cls, "B with A, D with C",
                 int(((j["class"] == cls) & (j.b == "A")
                      & (j.d == "C")).sum())))
  return rows


def frame_rows():
  o = read("orfs.tsv")
  if o is None or o.empty:
    return []
  rows = []
  for (arm, state), n in sorted(o.groupby(["arm", "state"]).size().items()):
    rows.append(("frames", arm, "", f"segments, frame {state}", int(n)))
  w = o.pivot_table(index=["sample_id", "gene"], columns="arm",
                    values="state", aggfunc="first").reset_index()
  for arm in [a for a in w.columns if a not in ("sample_id", "gene", "A")]:
    for label, m in (
        ("full in A, not in the arm", (w.A == "full") & (w[arm] != "full")
         & w[arm].notna()),
        ("full in the arm, not in A", (w[arm] == "full") & (w.A != "full")
         & w.A.notna())):
      for gene, n in sorted(w[m].gene.value_counts().items()):
        rows.append(("frames", arm, gene, label, int(n)))
  return rows


def correction_rows():
  s, j = read("correction_summary.tsv"), read("correction_judge.tsv")
  rows = []
  if s is not None:
    for variant, g in s.groupby("variant"):
      arm = "E" if variant == "full" else "E-all"
      for k in ("changed", "flagged", "insertions_changed"):
        rows.append(("correction", arm, "", f"columns {k}",
                     int(pd.to_numeric(g[k]).sum())))
  if j is not None and not j.empty:
    both = j[j.verdict_B == j.verdict_D]
    for (variant, v), n in sorted(both.groupby(
        ["variant", "verdict_B"]).size().items()):
      arm = "E" if variant == "full" else "E-all"
      rows.append(("correction", arm, "",
                   f"changed columns, B and D both: {v}", int(n)))
  return rows


def signature_rows():
  s = read("junction_signature_summary.tsv")
  if s is None or s.empty:
    return []
  rows = []
  for r in s.itertuples():
    for k in ("tested", "fit", "reads_tested", "reads_fit"):
      rows.append(("signature", "C", f"{r.grouping}: {r.group}", k,
                   getattr(r, k)))
  return rows


def main():
  rows = []
  for arm in ARMS:
    rows += arm_rows(arm)
  rows += judge_rows() + frame_rows() + correction_rows() + signature_rows()
  out = f"{tables_dir()}/../summary.tsv"
  pd.DataFrame(rows, columns=["section", "arm", "group", "item", "value"]
               ).to_csv(os.path.normpath(out), sep="\t", index=False)
  print(f"{os.path.normpath(out)}: {len(rows)} lines")


if __name__ == "__main__":
  main()
