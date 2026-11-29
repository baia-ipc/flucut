#!/usr/bin/env python3
"""The junction signature of the differences between A and C: at each
column where A calls a base that C does not, is it the base found at the
same distance on the other side of a deletion junction of the sample?

Usage:
  junction_signature.py [<junctions.tsv.gz> <references.fasta>] [--jobs <n>]
After collect_tables.py and judge_a_c.py.

<junctions.tsv.gz> is the junction table of the evaluation
deletion_junction_features (results/junctions.tsv.gz): per sample, the
junctions with at least 2 reads, as deleted stretches on the record of
<references.fasta> flucut-posthoc mapped to. Without it, only the reads
test is made. Each record is
aligned to the plain consensus of A to put the stretches on A's columns;
a stretch whose length on A differs by more than MAX_SHIFT from its
length on the record (A lacks it, having assembled the DI genome, or the
alignment of the record is unsure there) is left out. Where the plain
consensus of A is shorter than half that of C, A assembled a short DI
genome, the alignment of A with C pairs columns of different parts of
the segment, and the columns are not tested.

Two tests, both made for each column where A calls a base that C does
not (signature.py, across_reads.py):

  junctions  the base found at the same distance on the far side of
             the junctions whose deleted stretch holds the column near
             one of its ends, weighted by their reads, is A's base
             ("fits_a"); expected by chance: the share of A's base in
             the segment, and the same test with the far side shifted
             by 1 to 5 columns;
  reads      in IRMA's alignment of A, the reads carrying A's base that
             run across a junction (aligned past it, then clipped, the
             clipped bases found far away on the consensus) and carry
             there the base of their own far side; the column fits if
             these reads are at least half of the reads of A's base
             ("fits_reads").

They are made for the
classes of the differences between A and C that are not explained by
depth (base changed, junction misalignment in A, mixed-base call
changed); a column that A lacks (a base inserted in C) has no base of A
to test.

Writes, in results/tables/:
  junction_signature.tsv          one line per column of A
  junction_signature_summary.tsv  by class and kind, by segment, and by
                                  the verdict of B and D (judge_a_c.tsv)
"""

import glob
import os
import sys
from multiprocessing import Pool

import pandas as pd
import pysam

import across_reads  # noqa: E402
from irma_before_after.align import position_map  # noqa: E402
from studylib.tables import read_frame  # noqa: E402
from layout import irma_dir, read_arm_table, samples, tables_dir  # noqa
from irma_before_after.irma_output import SEGMENT, IrmaRun  # noqa: E402
from studylib.sequences import fasta_by_name  # noqa: E402
from signature import test_column  # noqa: E402

CLASSES = ["majority", "breakpoint", "threshold"]
MAX_SHIFT = 10   # columns
READS_FIT = 0.5  # share of the reads of A's base
NEAR = 3         # a stretch end facing a gap in A: the closest column within


def kind_group(kind):
  if kind.startswith("ambiguity"):
    return "mixed-base call"
  return {"substitution": "substitution", "indel": "indel",
          "plain_only": "plain consensus only"}.get(kind, kind)


def _near(m, pos):
  for d in range(NEAR + 1):
    for p in (pos - d, pos + d):
      if m.get(p) is not None:
        return m[p]
  return None


def junctions_on_a(rows, records, cons, maps):
  """The junctions of one sample and segment as (first, last deleted
  column of A, reads)."""
  out = []
  for r in rows.itertuples():
    if r.reference not in maps:
      maps[r.reference] = position_map(records[r.reference], cons)
    m = maps[r.reference]
    s, e = _near(m, int(r.start)), _near(m, int(r.end))
    if s is None or e is None:
      continue
    if abs((e - s) - (int(r.end) - int(r.start))) > MAX_SHIFT:
      continue
    out.append((s, e, int(r.reads)))
  return out


def columns_to_test():
  d = read_arm_table(f"{tables_dir()}/differences_c.tsv", "c", low_memory=False)
  d["alleles_a"] = d.alleles_a.fillna("")
  d["gene"] = d.gene.fillna("NA")  # the segment NA, read as missing
  d = d[d["class"].isin(CLASSES)].copy()
  d["group"] = d.kind.map(kind_group)
  return d.rename(columns={"class": "cls"})


def count_of(alleles, bases):
  """The reads of A carrying one of bases, from 'A:n C:n G:n T:n'."""
  d = dict(x.split(":") for x in str(alleles).split())
  return sum(int(d.get(b, 0)) for b in bases)


def read_test(bam, line, cons, alleles_a):
  """The reads test of one column (fills the fields of line)."""
  r = across_reads.column(bam, bam.references[0], cons, line["pos_a"],
                          line["added_a"])
  line.update(r)
  n = count_of(alleles_a, line["added_a"])
  line["reads_a_base"] = n
  line["share_across_far"] = (round(r["across_with_a_far"] / n, 4)
                              if n else "")
  line["fits_reads"] = (n > 0
                        and r["across_with_a_far"] >= READS_FIT * n)


def run_segment(args):
  """The columns of one sample and segment."""
  sid, gene, g, js, records, arm_a = args
  run_a = IrmaRun(arm_a)
  cons = run_a.plain(SEGMENT[gene])
  bams = glob.glob(f"{run_a.path}/A_{gene}*.bam")
  bam = pysam.AlignmentFile(bams[0]) if bams else None
  lines = []
  cons_c = IrmaRun(irma_dir("c", sid)).plain(SEGMENT[gene]) or ""
  short = cons is not None and len(cons) < len(cons_c) / 2
  on_a = (junctions_on_a(js, records, cons, {}) if cons and len(js)
          else [])
  for r in g.itertuples():
    line = {"sample_id": sid, "gene": gene, "class": r.cls,
            "kind": r.kind, "group": r.group,
            "pos_a": "" if pd.isna(r.pos_a) else int(r.pos_a),
            "a": r.amended_a, "c": r.amended_b,
            "junction_distance": r.junction_distance,
            "junctions_on_a": len(on_a)}
    if short:
      line["testable"] = "A is a short DI genome"
    elif pd.isna(r.pos_a) or cons is None:
      line["testable"] = "A lacks the column"
    else:
      line.update(test_column(cons, on_a, int(r.pos_a),
                              r.amended_a, r.amended_b))
      line["testable"] = (
          "A adds no base" if not line["added_a"]
          else "no junction near" if line["predicted"] == ""
          else "tested")
      if line["added_a"] and bam is not None:
        read_test(bam, line, cons, r.alleles_a)
    lines.append(line)
  return lines


def run(diffs, junctions, records, jobs):
  arm_a = {r["sample_id"]: r["irma_a"] for r in samples()}
  work = [(sid, gene, g, junctions[(junctions.sample_id == sid)
                                   & (junctions.gene == gene)],
           records, arm_a[sid])
          for (sid, gene), g in diffs.groupby(["sample_id", "gene"],
                                              sort=True)]
  with Pool(jobs) as pool:
    parts = pool.map(run_segment, work, chunksize=1)
  return pd.DataFrame([line for part in parts for line in part])


def with_verdicts(t):
  """The verdicts of B and D on the same column (judge_a_c.tsv)."""
  j = read_frame(f"{tables_dir()}/judge_a_c.tsv")
  j = j[j.kind != "long_indel"].copy()
  j["pos_a"] = pd.to_numeric(j.pos_a, errors="coerce")
  j = j[j.pos_a.notna()]
  j["pos_a"] = j.pos_a.astype(int)
  w = j.pivot_table(index=["sample_id", "gene", "pos_a"], columns="judge",
                    values="verdict", aggfunc="first").reset_index()
  w["verdict"] = [b if b == d and b in ("A", "C") else
                  "B and D differ or lack depth"
                  for b, d in zip(w.get("B", ""), w.get("D", ""))]
  key = t.pos_a.replace("", -1).astype(int)
  t = t.assign(_pos=key).merge(
      w[["sample_id", "gene", "pos_a", "verdict"]].rename(
          columns={"pos_a": "_pos"}), on=["sample_id", "gene", "_pos"],
      how="left").drop(columns="_pos")
  t["verdict"] = t.verdict.fillna("not judged")
  t.loc[t.verdict == "A", "verdict"] = "B and D side with A"
  t.loc[t.verdict == "C", "verdict"] = "B and D side with C"
  return t


def poisson_binomial_tail(ps, k):
  """P(at least k successes) of independent trials with chances ps."""
  dist = [1.0]
  for p in ps:
    nxt = [0.0] * (len(dist) + 1)
    for i, v in enumerate(dist):
      nxt[i] += v * (1 - p)
      nxt[i + 1] += v * p
    dist = nxt
  return sum(dist[k:])


def summarise(t, by, label):
  rows = []
  for key, g in t.groupby(by, sort=True):
    key = key if isinstance(key, tuple) else (key,)
    tested = g[g.testable == "tested"]
    fits = int((tested.fits_a == True).sum())  # noqa: E712
    comp = pd.to_numeric(tested.chance_composition)
    shifted = pd.to_numeric(tested.chance_shifted, errors="coerce")
    ctl = tested[tested.added_c != ""]
    rd = g[g.testable.isin(["tested", "no junction near"])].copy()
    rd["reads_a_base"] = pd.to_numeric(rd.reads_a_base,
                                       errors="coerce").fillna(0)
    rd = rd[rd.reads_a_base > 0]
    row = {"grouping": label, "group": " / ".join(map(str, key)),
           "columns": len(g),
           "a_short_di_genome": int(
               (g.testable == "A is a short DI genome").sum()),
           "a_lacks_column": int((g.testable == "A lacks the column").sum()),
           "a_adds_no_base": int((g.testable == "A adds no base").sum()),
           "no_junction_near": int((g.testable == "no junction near").sum()),
           "tested": len(tested), "fit": fits,
           "fit_share": round(fits / len(tested), 4) if len(tested) else "",
           "expected_composition": round(comp.mean(), 4) if len(tested) else "",
           "expected_shifted": (round(shifted.mean(), 4)
                                if shifted.notna().any() else ""),
           "p_composition": (f"{poisson_binomial_tail(list(comp), fits):.3g}"
                             if len(tested) else ""),
           "c_control_tested": len(ctl),
           "c_control_fit": int((ctl.fits_c == True).sum()),  # noqa: E712
           "reads_tested": int((rd.reads_a_base > 0).sum()),
           "reads_fit": int((rd.fits_reads == True).sum()),  # noqa: E712
           "reads_fit_share": (round((rd.fits_reads == True).sum()  # noqa: E712
                                     / (rd.reads_a_base > 0).sum(), 4)
                               if (rd.reads_a_base > 0).any() else ""),
           "median_share_across_far": (
               round(pd.to_numeric(rd.share_across_far).median(), 4)
               if (rd.reads_a_base > 0).any() else "")}
    rows.append(row)
  return rows


def main():
  args = sys.argv[1:]
  jobs = 8
  if "--jobs" in args:
    i = args.index("--jobs")
    jobs = int(args[i + 1])
    del args[i:i + 2]
  fields = ["sample_id", "gene", "reference", "start", "end", "reads"]
  if len(args) == 2:
    records = fasta_by_name(args[1])
    junctions = read_frame(args[0], usecols=fields)
  elif not args:
    records, junctions = {}, pd.DataFrame(columns=fields)
  else:
    sys.exit(__doc__)
  out = f"{tables_dir()}/junction_signature.tsv"
  summary = f"{tables_dir()}/junction_signature_summary.tsv"
  t = run(columns_to_test(), junctions, records, jobs)
  t = with_verdicts(t)
  cols = ["sample_id", "gene", "class", "kind", "group", "pos_a", "a", "c",
          "verdict", "junction_distance", "junctions_on_a", "testable",
          "added_a", "added_c", "junctions_near", "junction_reads_near",
          "offset", "predicted", "fits_a", "fits_c", "chance_composition",
          "chance_shifted", "reads_a_base", "reads_across",
          "across_same_as_far", "across_with_a", "across_with_a_far",
          "share_across_far", "fits_reads"]
  t = t.reindex(columns=cols).fillna("")
  t = t.sort_values(["sample_id", "gene", "class", "kind", "pos_a"],
                    key=lambda s: s.astype(str), kind="stable")
  t.to_csv(out, sep="\t", index=False)
  rows = (summarise(t, ["class", "group"], "class and kind")
          + summarise(t[t["class"] != "threshold"], ["gene"],
                      "segment (base changed and junction misalignment)")
          + summarise(t[t["class"] != "threshold"], ["verdict"],
                      "verdict of B and D (base changed and junction "
                      "misalignment)")
          + summarise(t[t["class"] != "threshold"].assign(all="all"),
                      ["all"], "base changed and junction misalignment"))
  s = pd.DataFrame(rows)
  s.to_csv(summary, sep="\t", index=False)
  print(f"{out}: {len(t)} columns")
  print(s.to_string(index=False))


if __name__ == "__main__":
  main()
