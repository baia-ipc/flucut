#!/usr/bin/env python3
# (c) 2026 Giorgio Gonnella
"""The positions that an arm changes in the most samples.

  common_positions.py --positions <deletions_positions.tsv> --out <file>
      [--merge-distance D] [--min-samples K]

<deletions_positions.tsv> is written by count_events.py. Changed positions
of the same segment at most <merge-distance> bases from a position that
more samples change are one site, named by that position. Writes the sites
that at least <min-samples> samples change, most samples first:

  gene  site_position  samples  other_residue  indel  synonymous
  unreadable  outside_coding

The last five columns split the samples by the most consequential effect
that any of their changes at the site has on the protein, in this order:
another residue, an insertion or deletion, a synonymous codon, a codon read
as N or as an ambiguity code, a position outside the aligned coding
sequence; they add up to `samples`.
"""

import argparse
from collections import Counter

import pandas as pd

EFFECTS = [("other_residue", ("missense", "nonsense")),
           ("indel", ("indel",)),
           ("synonymous", ("synonymous",)),
           ("unreadable", ("unreadable", "ambiguous")),
           ("outside_coding", ("outside the aligned coding sequence",))]
COLUMNS = ["gene", "site_position", "samples"] + [e for e, _ in EFFECTS]


def effect_rank(effect: str) -> int:
  """0 for the most consequential effect; the last for an unknown one."""
  for rank, (_, names) in enumerate(EFFECTS):
    if effect in names:
      return rank
  return len(EFFECTS) - 1


def assign_sites(rows: pd.DataFrame, distance: int) -> dict:
  """{position: site position} for the positions of one segment: the
  position changed in the most samples takes the unassigned positions
  within <distance> of it, then the next one."""
  carried = rows.groupby("position").sample_id.nunique()
  order = sorted(carried.index, key=lambda p: (-carried[p], p))
  taken = {}
  for p in order:
    if p in taken:
      continue
    for q in range(p - distance, p + distance + 1):
      if q in carried.index and q not in taken:
        taken[q] = p
  return taken


def common_sites(positions: pd.DataFrame, distance: int, minimum: int):
  """The table of sites (see the module's description)."""
  out = []
  for gene, part in positions.groupby("gene", sort=True):
    part = part.assign(
        site_position=part.position.map(assign_sites(part, distance)),
        rank=part.effect.map(effect_rank))
    per = part.groupby(["site_position", "sample_id"])["rank"].min()
    for site, ranks in per.groupby(level=0):
      count = Counter(ranks.values)
      row = {"gene": gene, "site_position": site, "samples": len(ranks)}
      row |= {name: count[i] for i, (name, _) in enumerate(EFFECTS)}
      out.append(row)
  table = pd.DataFrame(out, columns=COLUMNS)
  table = table[table.samples >= minimum]
  return table.sort_values(["samples", "gene", "site_position"],
                           ascending=[False, True, True])


def main():
  ap = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
  ap.add_argument("--positions", required=True)
  ap.add_argument("--out", required=True)
  ap.add_argument("--merge-distance", type=int, default=5)
  ap.add_argument("--min-samples", type=int, default=3)
  args = ap.parse_args()
  t = pd.read_csv(args.positions, sep="\t", keep_default_na=False)
  t = t[t.position != ""].astype({"position": int})
  table = common_sites(t, args.merge_distance, args.min_samples)
  table.to_csv(args.out, sep="\t", index=False)
  print(f"{len(table)} sites from {len(t)} positions")


if __name__ == "__main__":
  main()
