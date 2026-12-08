#!/usr/bin/env python3
"""The tables over the samples, from scores.tsv and positions.tsv.

Usage:
  tables.py
Writes, in results/tables/:
  scores_summary.tsv  one line per arm and mixture band (0%, 10-40%,
                      50-90%): the samples, those assembled and those
                      whose consensus carries the deletion; the
                      DI-specific substitutions kept (DI base), masked
                      (N), given as a mixed code, corrected (full base) or
                      other (another base, a deleted position, not
                      reached or not assembled); errors in the segment
                      with the deletion, N
  by_sample.tsv       one line per sample, the same measures of each arm
                      side by side
"""

import pandas as pd

from layout import ARMS, tables_dir

OUTCOME_GROUPS = {
    "kept": ["DI base"], "masked": ["N"],
    "mixed": ["mixed with the full base", "mixed without the full base"],
    "corrected": ["full base"],
}


def substitution_counts(p):
  """kept / masked / mixed / corrected / other counts of positions."""
  counts = {name: int(p.outcome.isin(o).sum())
            for name, o in OUTCOME_GROUPS.items()}
  counts["other"] = len(p) - sum(counts.values())
  counts["di_substitutions"] = len(p)
  return counts


def carries(s):
  return int(s.carries_deletion.fillna(False).astype(bool).sum())


def summary(scores, positions):
  rows = []
  for (arm, band), g in scores.groupby(["arm", "band"], sort=False):
    p = positions[(positions.arm == arm) & (positions.band == band)]
    rows.append({
        "arm": arm, "band": band, "samples": len(g),
        "assembled": int(g.assembled.sum()),
        "carries_deletion": carries(g), **substitution_counts(p),
        "errors": int(g.errors.sum()),
        "median_errors": g.errors.median(),
        "other_base": int(g.other_base.sum()),
        "deleted": int(g.deleted.sum()),
        "inserted": int(g.inserted.sum()),
        "mixed_without_full": int(g.mixed_without_full.sum()),
        "junction_errors": int(g.junction_errors.sum()),
        "n": int(g.n.sum()), "median_n": g.n.median()})
  order = {a: i for i, a in enumerate(ARMS)}
  bands = {"0%": 0, "10-40%": 1, "50-90%": 2}
  out = pd.DataFrame(rows)
  return out.sort_values(["arm", "band"], key=lambda c: c.map(
      order if c.name == "arm" else bands)).reset_index(drop=True)


def by_sample(scores, positions):
  parts = []
  for arm in ARMS:
    s = scores[scores.arm == arm].set_index("sample")
    p = positions[positions.arm == arm]
    subs = (p.groupby("sample").apply(
        lambda q: pd.Series(substitution_counts(q)), include_groups=False)
        if len(p) else pd.DataFrame())
    t = pd.DataFrame({
        "carries_deletion": s.carries_deletion.fillna(False).astype(bool),
        "errors": s.errors, "n": s.n})
    t = t.join(subs.reindex(columns=["kept", "masked", "mixed", "corrected",
                                     "other"]))
    parts.append(t.add_suffix(f"_{arm}"))
  info = scores.drop_duplicates("sample").set_index("sample")[
      ["genome", "mixture", "band"]]
  return info.join(parts).reset_index().sort_values(
      ["genome", "mixture"])


def main():
  scores = pd.read_csv(f"{tables_dir()}/scores.tsv", sep="\t")
  positions = pd.read_csv(f"{tables_dir()}/positions.tsv", sep="\t",
                          keep_default_na=False)
  s = summary(scores, positions)
  s.to_csv(f"{tables_dir()}/scores_summary.tsv", sep="\t", index=False)
  by_sample(scores, positions).to_csv(
      f"{tables_dir()}/by_sample.tsv", sep="\t", index=False)
  print(s.to_string(index=False))


if __name__ == "__main__":
  main()
