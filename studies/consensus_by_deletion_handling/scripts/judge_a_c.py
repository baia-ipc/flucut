#!/usr/bin/env python3
"""At the positions where the consensus of C differs from that of A, which
of the two do the arms without deletion reads (B, D) agree with?

Usage:
  judge_a_c.py
After collect_tables.py (results/tables/differences_{b,c,d}.tsv).

B (5' terminal reads only) and D (all reads but the deletion reads) contain
no read of a DI genome, so they sample the full genomes directly. Each
difference between A and C (class base changed, junction misalignment in
A, mixed-base call changed or DI genome assembled; not those explained by
low depth) is looked up in each of them, in the coordinates of A:

  - a column of A (substitution, ambiguity, base deleted in C): the base
    of the judge there is its amended base if it differs from A, else the
    base of A;
  - bases that A lacks (inserted in C): the bases the judge inserts after
    the same column of A, if any;
  - a long indel (at least 20 nt) is judged as one event: the judge sides
    with the arm whose state (stretch present or absent) it shares over
    most of the stretch.

The amended consensus is N where fewer than MIN_CONS_SUPPORT (50) reads
agree, so a judge with N there has no verdict ("no depth").

Writes results/tables/judge_a_c.tsv, one line per event and judge:
sample_id, gene, class, kind, pos_a (or near_a for bases A lacks),
columns, a, c, judge, judged (the bases of the judge) and verdict
(C, A, other, no depth).
"""

import os
import sys

import pandas as pd


from layout import read_arm_table, tables_dir  # noqa: E402

CLASSES = ["majority", "breakpoint", "threshold", "di_assembled"]


def _lookup(judge_diffs):
  """The amended bases of a judge that differ from A: by column of A,
  and the bases it inserts after a column of A."""
  at, ins = {}, {}
  for r in judge_diffs.itertuples():
    key = (r.sample_id, r.gene)
    if pd.notna(r.pos_a):
      at[key + (int(r.pos_a),)] = r.amended_b
    else:
      k = key + (int(r.near_a),)
      ins[k] = ins.get(k, "") + str(r.amended_b)
  return at, ins


def _verdict(a, c, j):
  if "N" in j:
    return "no depth"
  if j == c:
    return "C"
  if j == a:
    return "A"
  return "other"


def _events(diffs_c):
  """The differences between A and C, grouped into events: one per
  column of A, one per run of bases A lacks, one per long indel."""
  d = diffs_c[diffs_c["class"].isin(CLASSES)
              & (diffs_c.kind != "plain_only")]
  for (sid, gene, run), g in d[d.kind == "long_indel"].groupby(
          ["sample_id", "gene", "run_start"]):
    yield sid, gene, "di_assembled", "long_indel", g
  rest = d[d.kind != "long_indel"]
  cols = rest[rest.pos_a.notna()]
  for i, sid, gene, cls, kind in zip(cols.index, cols.sample_id, cols.gene,
                                     cols["class"], cols.kind):
    yield sid, gene, cls, kind, cols.loc[[i]]
  ins = rest[rest.pos_a.isna()]
  for (sid, gene, near), g in ins.groupby(["sample_id", "gene", "near_a"]):
    yield sid, gene, g["class"].iloc[0], g.kind.iloc[0], g


def _judge_long(g, at, ins):
  """A long indel: present in C and absent in A, or the reverse."""
  sid, gene = g.sample_id.iloc[0], g.gene.iloc[0]
  if g.pos_a.isna().all():  # A lacks the stretch
    near = int(g.near_a.iloc[0])
    j = ins.get((sid, gene, near), "")
    if j.count("N") > len(j) / 2:
      return j, "no depth"
    return j, ("C" if len(j.replace("-", "")) >= len(g) / 2 else "A")
  js = [at.get((sid, gene, int(p)), "x") for p in g.pos_a]
  if sum(b == "N" for b in js) > len(js) / 2:
    return "".join(js), "no depth"
  gap = sum(b == "-" for b in js)
  return "".join(js), ("C" if gap >= len(js) / 2 else "A")


def judge(diffs_c, judge_diffs, name):
  at, ins = _lookup(judge_diffs)
  out = []
  for sid, gene, cls, kind, g in _events(diffs_c):
    line = {"sample_id": sid, "gene": gene, "class": cls, "kind": kind,
            "columns": len(g), "judge": name}
    if kind == "long_indel":
      line["pos_a"] = (g.pos_a.min() if g.pos_a.notna().any()
                       else f"({int(g.near_a.iloc[0])})")
      line["a"] = "".join(g.amended_a.astype(str))
      line["c"] = "".join(g.amended_b.astype(str))
      line["judged"], line["verdict"] = _judge_long(g, at, ins)
    elif g.pos_a.notna().all():
      r = g.iloc[0]
      line["pos_a"] = int(r.pos_a)
      line["a"], line["c"] = r.amended_a, r.amended_b
      line["judged"] = at.get((sid, gene, int(r.pos_a)), r.amended_a)
      line["verdict"] = _verdict(line["a"], line["c"], line["judged"])
    else:
      near = int(g.near_a.iloc[0])
      line["pos_a"] = f"({near})"
      line["a"] = ""
      line["c"] = "".join(g.amended_b.astype(str))
      line["judged"] = ins.get((sid, gene, near), "")
      line["verdict"] = _verdict("", line["c"], line["judged"])
    out.append(line)
  return out


def main():
  tables = tables_dir()
  out = f"{tables}/judge_a_c.tsv"
  diffs_c = read_arm_table(f"{tables}/differences_c.tsv", "c",
                           low_memory=False)
  lines = []
  for name, path, arm in (("B", f"{tables}/differences_b.tsv", "b"),
                          ("D", f"{tables}/differences_d.tsv", "d")):
    lines += judge(diffs_c, read_arm_table(path, arm, low_memory=False),
                   name)
  t = pd.DataFrame(lines, columns=[
      "sample_id", "gene", "class", "kind", "pos_a", "columns", "a", "c",
      "judge", "judged", "verdict"])
  t.to_csv(out, sep="\t", index=False)
  print(f"{out}: {len(t) // 2} differences between A and C, judged by "
        "B and D")
  print(t.groupby(["judge", "class", "verdict"]).size().unstack(
      fill_value=0).to_string())


if __name__ == "__main__":
  main()
