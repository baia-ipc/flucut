#!/usr/bin/env python3
# (c) 2026 Giorgio Gonnella
"""The stretches of a segment that cutting the deletion reads changes.

A sample's changed positions on a segment, of one error (error_types.py),
at most GAP bases apart, are one stretch: the effect of one deletion, which
changes a whole run of positions and not one. Stretches of different
samples that overlap are one common stretch, which spans all of them.

  stretches(positions, gap)         the stretches of every sample
  common_stretches(stretches)       the common stretches, most samples first

<positions> has the columns sample_id, segment, gene, error, position and
effect (the effect of the change on the protein, count_events.py).
"""

import pandas as pd

GAP = 10      # bases: changed positions this close are one stretch

# the effects, from the most consequential; a stretch (or a sample in a
# common stretch) takes the first one any of its positions has
EFFECTS = [("other_residue", ("missense", "nonsense")),
           ("indel", ("indel",)),
           ("synonymous", ("synonymous",)),
           ("unreadable", ("unreadable", "ambiguous")),
           ("outside_coding", ("outside the aligned coding sequence",))]
EFFECT_NAMES = [name for name, _ in EFFECTS]


def effect_rank(effect: str) -> int:
  """0 for the most consequential effect; the last for an unknown one."""
  for rank, (_, names) in enumerate(EFFECTS):
    if effect in names:
      return rank
  return len(EFFECTS) - 1


def _runs(values, gap):
  """The runs of the sorted integers <values> with at most <gap> between
  neighbours, as (first, last, count)."""
  runs, first, last, count = [], values[0], values[0], 1
  for v in values[1:]:
    if v - last <= gap:
      last, count = v, count + 1
    else:
      runs.append((first, last, count))
      first, last, count = v, v, 1
  runs.append((first, last, count))
  return runs


def stretches(positions: pd.DataFrame, gap: int = GAP) -> pd.DataFrame:
  """One row for each stretch: sample_id, gene, error, start, end (the
  first and the last changed position), positions (how many) and effect (a
  name of EFFECT_NAMES)."""
  rows = []
  keys = ["sample_id", "segment", "gene", "error"]
  for (sample, _, gene, error), part in positions.groupby(keys, sort=True):
    ranks = part.assign(rank=part.effect.map(effect_rank))
    for first, last, count in _runs(sorted(part.position.unique()), gap):
      inside = ranks[(ranks.position >= first) & (ranks.position <= last)]
      rows.append({"sample_id": sample, "gene": gene, "error": error,
                   "start": first, "end": last, "positions": count,
                   "effect": EFFECT_NAMES[inside["rank"].min()]})
  columns = ["sample_id", "gene", "error", "start", "end", "positions",
             "effect"]
  return pd.DataFrame(rows, columns=columns)


def common_stretches(found: pd.DataFrame) -> pd.DataFrame:
  """The stretches of different samples that overlap, as one stretch from
  the first start to the last end: gene, start, end, samples, and the
  samples by their most consequential effect in it (columns of
  EFFECT_NAMES). Most samples first."""
  out = []
  for gene, part in found.groupby("gene", sort=True):
    part = part.sort_values(["start", "end"])
    groups, last = [], None
    for row in part.itertuples():
      if last is not None and row.start <= last:
        groups[-1].append(row)
        last = max(last, row.end)
      else:
        groups.append([row])
        last = row.end
    for members in groups:
      by_sample = {}
      for m in members:
        rank = EFFECT_NAMES.index(m.effect)
        by_sample[m.sample_id] = min(rank, by_sample.get(m.sample_id, rank))
      row = {"gene": gene, "start": min(m.start for m in members),
             "end": max(m.end for m in members),
             "samples": len(by_sample)}
      for rank, name in enumerate(EFFECT_NAMES):
        row[name] = sum(r == rank for r in by_sample.values())
      out.append(row)
  table = pd.DataFrame(out, columns=["gene", "start", "end", "samples"]
                       + EFFECT_NAMES)
  return table.sort_values(["samples", "gene", "start"],
                           ascending=[False, True, True])
