#!/usr/bin/env python3
"""The three consensus sequences of each sample compared with each other,
column by column, on the columns of the arm irma_before.

Usage:
  compare_arms.py [<jobs>]
After the arms have run. For every sample and segment the consensus of
the arms dipscan and irma_after is projected on that of irma_before
(global alignment). A column is changed in an arm if the arm has another
character than irma_before there.

Writes, in results/tables/:
  comparison_segments.tsv   one line per sample and segment: the lengths,
      per arm the changed columns (to N, to a mixed code, to another
      base, to a gap, from N or a mixed code to a base), the inserted
      bases, the columns in gaps and insertions of 20 or more, and the
      columns where both arms changed: to the same character
      (both_same), to different ones (both_different), or only one arm
      changed (only_dipscan, only_after)
  comparison_samples.tsv    the same, summed over the segments
  comparison_positions.tsv  the columns changed in at least one arm
"""

import os
import sys
from multiprocessing import Pool

import pandas as pd

from alignment import IUPAC, project, runs
from fasta_io import by_gene, read_fasta
from layout import consensus_path, samples, tables_dir

LONG = 20
ARMS = ("dipscan", "irma_after")


def kind(b, o):
  """How character o of an arm differs from character b of irma_before
  (None: it does not)."""
  if o is None or o == b:
    return None
  if o == "-":
    return "to_gap"
  if o == "N":
    return "to_n"
  if b == "N":
    return "from_n"
  if len(IUPAC.get(o, "")) > 1:
    return "to_mixed"
  if len(IUPAC.get(b, "")) > 1:
    return "from_mixed"
  return "to_base"


KINDS = ("to_n", "to_mixed", "to_base", "to_gap", "from_n", "from_mixed")


def arm_view(base, other):
  """at, insertions of `other` on `base`; the same sequence needs no
  alignment."""
  if other is None or not other.strip("N"):
    return None
  if other == base:
    return {i: c for i, c in enumerate(base, 1)}, {}
  return project(base, other)


def arm_counts(base, view):
  out = {k: 0 for k in KINDS}
  out.update(changed=0, inserted=0, long_gap_columns=0,
             long_insertion_columns=0)
  if view is None:
    return out
  at, ins = view
  for i, o in at.items():
    k = kind(base[i - 1], o)
    if k:
      out[k] += 1
      out["changed"] += 1
  gaps = [i for i, o in at.items() if o == "-"]
  out["long_gap_columns"] = sum(b - a + 1 for a, b in runs(gaps)
                                if b - a + 1 >= LONG)
  out["inserted"] = sum(ins.values())
  out["long_insertion_columns"] = sum(n for n in ins.values() if n >= LONG)
  return out


def pair_counts(base, views):
  d, a = views
  out = dict(both_same=0, both_different=0, only_dipscan=0, only_after=0)
  if d is None or a is None:
    return out
  for i in set(d[0]) & set(a[0]):
    kd, ka = kind(base[i - 1], d[0][i]), kind(base[i - 1], a[0][i])
    if kd and ka:
      out["both_same" if d[0][i] == a[0][i] else "both_different"] += 1
    elif kd:
      out["only_dipscan"] += 1
    elif ka:
      out["only_after"] += 1
  return out


def compare_segment(sample, gene, seqs):
  """One line of comparison_segments.tsv and the changed columns."""
  base = seqs["irma_before"]
  row = {"sample": sample, "segment": gene,
         "length_irma_before": len(base)}
  if not base or not base.strip("N"):
    return {**row, "assembled": False}, []
  views = [arm_view(base, seqs.get(arm)) for arm in ARMS]
  row["assembled"] = True
  for arm, view in zip(ARMS, views):
    row[f"length_{arm}"] = len(seqs.get(arm) or "")
    row.update({f"{k}_{arm}": v
                for k, v in arm_counts(base, view).items()})
  row.update(pair_counts(base, views))
  changed = set()
  for view in views:
    if view:
      changed |= {i for i, o in view[0].items()
                  if kind(base[i - 1], o)}
  positions = [{"sample": sample, "segment": gene, "position": i,
                "irma_before": base[i - 1],
                **{arm: (v[0].get(i) if v else None)
                   for arm, v in zip(ARMS, views)}}
               for i in sorted(changed)]
  return row, positions


def compare_sample(sample):
  records = {arm: by_gene(read_fasta(consensus_path(arm, sample)))
             if os.path.exists(consensus_path(arm, sample)) else {}
             for arm in ("irma_before",) + ARMS}
  rows, positions = [], []
  for gene, base in records["irma_before"].items():
    seqs = {"irma_before": base,
            **{arm: records[arm].get(gene) for arm in ARMS}}
    row, pos = compare_segment(sample, gene, seqs)
    rows.append(row)
    positions += pos
  return rows, positions


def main():
  jobs = int(sys.argv[1]) if len(sys.argv) > 1 else 4
  names = [s["sample"] for s in samples()
           if os.path.exists(consensus_path("irma_before", s["sample"]))]
  with Pool(jobs) as pool:
    parts = pool.map(compare_sample, names)
  segments = pd.DataFrame([r for rows, _ in parts for r in rows])
  positions = pd.DataFrame(
      [p for _, pos in parts for p in pos],
      columns=["sample", "segment", "position", "irma_before", "dipscan",
               "irma_after"])
  os.makedirs(tables_dir(), exist_ok=True)
  segments.to_csv(f"{tables_dir()}/comparison_segments.tsv", sep="\t",
                  index=False)
  positions.to_csv(f"{tables_dir()}/comparison_positions.tsv", sep="\t",
                   index=False)
  numbers = segments.select_dtypes("number").columns
  segments.groupby("sample")[list(numbers)].sum().reset_index().to_csv(
      f"{tables_dir()}/comparison_samples.tsv", sep="\t", index=False)
  print(f"{len(names)} samples, {len(segments)} segments, "
        f"{len(positions)} columns changed in an arm")


if __name__ == "__main__":
  main()
