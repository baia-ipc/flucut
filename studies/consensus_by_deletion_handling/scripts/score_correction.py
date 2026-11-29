#!/usr/bin/env python3
"""Score arm E (the consensus of C corrected by read class) like the
other arms, in its two variants: judged against the full templates
(variant full) and against all reads that are not DI reads (all).

Usage:
  score_correction.py [<jobs>]
After the correction (correct_consensus.py) and the tables of the arms
(collect_tables.py).

  judge  every column E changes (corrections.tsv) is looked up in B
         (full templates only) and D (all reads but the deletion reads),
         which have no read of a DI genome: does the judge call E's
         character there ("E"), C's ("C"), another ("other"), or N ("no
         depth")? The column of C is put on B and D by aligning the plain
         consensus. An insertion is E's if the judge has at least half
         its bases between the two columns, C's if it has none.
  bias   the positions where B (or D) calls another base than A, with at
         least 50 reads on both sides (class base changed, substitutions:
         the allele bias of the DI genomes), put on C: does C call B's
         (D's) base, and does E?

Writes, in results/tables/: correction_judge.tsv,
correction_bias.tsv and correction_summary.tsv (per sample and segment:
columns changed, flagged, insertions, N of C and E, from segments.tsv of
each sample).
"""

import os
import sys
from multiprocessing import Pool

import pandas as pd

from studylib.align import position_map  # noqa: E402
from layout import (corrected_dir, irma_dir, read_arm_table, samples,
                    tables_dir)  # noqa: E402
from compare import _amended_at  # noqa: E402
from irma_arms import SEGMENT, IrmaRun  # noqa: E402

VARIANTS = ["full", "all"]


class Segment:
  """The consensus of one segment in arms A-E, and the maps between
  their plain columns."""

  def __init__(self, row, gene, variant):
    sid = row["sample_id"]
    n = SEGMENT[gene]
    self.runs = {"A": IrmaRun(row["irma_a"]),
                 **{a.upper(): IrmaRun(irma_dir(a, sid)) for a in "bcd"}}
    self.plain = {a: r.plain(n) for a, r in self.runs.items()}
    self.am = {a: (_amended_at(self.plain[a], r.amended(n))
                   if self.plain[a] and r.amended(n) else {})
               for a, r in self.runs.items()}
    self.maps = {}
    c = pd.read_csv(f"{corrected_dir(sid, variant)}/corrections.tsv",
                    sep="\t",
                    keep_default_na=False, na_values=[""])
    self.changes = c[c.gene == gene]
    self.e_at = dict(self.am["C"])
    for r in self.changes.itertuples():
      if r.decision == "changed":
        self.e_at[int(r.column)] = r.call_corrected

  def map(self, x, y):
    if (x, y) not in self.maps:
      self.maps[(x, y)] = (position_map(self.plain[x], self.plain[y])
                           if self.plain[x] and self.plain[y] else {})
    return self.maps[(x, y)]

  def at(self, arm, col):
    """The amended character of arm at its plain column col."""
    return "-" if col is None else self.am[arm].get(col, "-")


def verdict(judge, e, c):
  if judge == "N":
    return "no depth"
  if judge == e:
    return "E"
  if judge == c:
    return "C"
  return "other"


def judge_segment(seg, sid, gene):
  rows = []
  for r in seg.changes.itertuples():
    if r.decision.startswith("flagged"):
      continue
    col = int(r.column)
    line = {"sample_id": sid, "gene": gene, "column_c": col,
            "decision": r.decision, "c": r.call_c,
            "e": r.call_corrected, "reference": int(r.reference),
            "di": int(r.di)}
    for j in "BD":
      m = seg.map("C", j)
      if r.decision == "insertion changed":
        lo, hi = m.get(col), m.get(col + 1)
        ins = r.call_corrected.lstrip("+")
        got = (hi - lo - 1) if lo is not None and hi is not None \
            else -1
        line[j] = (got if got >= 0 else "")
        line[f"verdict_{j}"] = (
            "no depth" if got < 0 else "E" if got * 2 >= len(ins)
            else "C" if got == 0 else "other")
      else:
        ch = seg.at(j, m.get(col))
        line[j] = ch
        line[f"verdict_{j}"] = verdict(ch, r.call_corrected, r.call_c)
    rows.append(line)
  return rows


def bias_segment(seg, sid, gene, diffs):
  rows = []
  a_to_c = seg.map("A", "C")
  for judge, d in diffs.items():
    g = d[(d.sample_id == sid) & (d.gene == gene)]
    for r in g.itertuples():
      pc = a_to_c.get(int(r.pos_a))
      c = seg.at("C", pc)
      e = "-" if pc is None else seg.e_at.get(pc, "-")
      line = {"sample_id": sid, "gene": gene, "judge": judge,
              "pos_a": int(r.pos_a), "a": r.amended_a,
              "judge_base": r.amended_b, "column_c": pc or "",
              "c": c, "e": e}
      for arm, ch in (("c", c), ("e", e)):
        line[f"outcome_{arm}"] = (
            "judge's base" if ch == r.amended_b else
            "A's base" if ch == r.amended_a else
            "N" if ch == "N" else "other")
      rows.append(line)
  return rows


def score_sample(args):
  row, diffs = args
  sid = row["sample_id"]
  judged, bias, tabs = [], [], []
  for variant in VARIANTS:
    seg_tab = pd.read_csv(f"{corrected_dir(sid, variant)}/segments.tsv",
                          sep="\t", keep_default_na=False,
                          na_values=[""])
    for gene in seg_tab.gene:
      seg = Segment(row, gene, variant)
      judged += [{"variant": variant, **x}
                 for x in judge_segment(seg, sid, gene)]
      bias += [{"variant": variant, **x}
               for x in bias_segment(seg, sid, gene, diffs)]
    tabs.append(seg_tab.assign(sample_id=sid, variant=variant))
  return judged, bias, pd.concat(tabs, ignore_index=True)


def bias_positions():
  """The substitutions of class base changed, A against B and against D."""
  out = {}
  for name, path, arm in (("B", f"{tables_dir()}/differences_b.tsv", "b"),
                          ("D", f"{tables_dir()}/differences_d.tsv", "d")):
    d = read_arm_table(path, arm, low_memory=False)
    out[name] = d[(d["class"] == "majority") & (d.kind == "substitution")
                  & d.pos_a.notna()][["sample_id", "gene", "pos_a",
                                      "amended_a", "amended_b"]]
  return out


def main():
  jobs = int(sys.argv[1]) if len(sys.argv) > 1 else 8
  rows = [r for r in samples()
          if all(os.path.exists(f"{corrected_dir(r['sample_id'], v)}/"
                                "segments.tsv") for v in VARIANTS)]
  diffs = bias_positions()
  work = [(r, {k: v[v.sample_id == r["sample_id"]]
               for k, v in diffs.items()})
          for r in rows]
  with Pool(jobs) as pool:
    parts = pool.map(score_sample, work, chunksize=1)
  judged = pd.DataFrame([x for p in parts for x in p[0]])
  bias = pd.DataFrame([x for p in parts for x in p[1]])
  segs = pd.concat([p[2] for p in parts], ignore_index=True)
  for t, name, key in (
          (judged, "correction_judge", ["variant", "sample_id", "gene",
                                        "column_c"]),
          (bias, "correction_bias", ["variant", "judge", "sample_id",
                                     "gene", "pos_a"]),
          (segs, "correction_summary", ["variant", "sample_id", "gene"])):
    t.sort_values(key, kind="stable").to_csv(
        f"{tables_dir()}/{name}.tsv", sep="\t", index=False)
  print(f"{len(rows)} samples; {len(judged)} columns changed")
  print(judged.groupby(["variant", "decision", "verdict_B", "verdict_D"])
        .size().to_string())
  print(bias.groupby(["variant", "judge", "outcome_c", "outcome_e"]).size()
        .to_string())


if __name__ == "__main__":
  main()
