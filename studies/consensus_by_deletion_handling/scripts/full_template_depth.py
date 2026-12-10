#!/usr/bin/env python3
"""At what depth does the majority of the 5' terminal reads stop being a
reliable call?

Usage:
  full_template_depth.py <seed>
After arm B (IRMA on the 5' terminal reads).

At the columns where B is well covered (at least MIN_DEPTH reads, bases
and deletions) and called (the most frequent of A, C, G, T and the
deletion is the base of B's plain consensus), the 5' terminal reads are
subsampled: n reads are drawn from the counts of the column (with
replacement; MIN_DEPTH is far above the largest n), REPLICATES times for
each n, and the most frequent allele of the draw is compared with B's
call. A draw is wrong if another allele is more frequent, tied if
another allele is as frequent. The counts are IRMA's: the bases of
tables/*-allAlleles.txt (which pass IRMA's quality filter) and the
deletions of tables/*-coverage.txt.

The columns are grouped: all called columns; those where the minority
allele (deletions included) is under MIN_AMBIG (a clean call) or at or
above it (a mixed column, where B's amended consensus has an ambiguity
code); in a homopolymer (the column and a neighbour on each side, or
two on one side, carry the same base) or not; and, where the dataset
gives the chemistry of each sample, the clean columns of each chemistry.

Writes results/tables/full_template_depth.tsv (depth, group, columns,
draws, wrong, tied, their shares, the seed) and the figure
results/figures/full_template_depth.{pdf,png}.
"""

import os
import sys

import numpy as np
import pandas as pd

from layout import figures_dir, irma_dir, samples, tables_dir  # noqa
from irma_before_after.irma_output import GENES, IrmaRun  # noqa: E402

MIN_DEPTH = 500
MIN_AMBIG = 0.20
DEPTHS = [3, 5, 7, 10, 15, 20, 25, 30, 40, 50, 75, 100]
REPLICATES = 20
ALLELES = "ACGT-"


def homopolymer(seq, i):
  """Is the 0-based column i in a run of at least 3 equal bases?"""
  b = seq[i]
  left = i >= 1 and seq[i - 1] == b
  right = i + 1 < len(seq) and seq[i + 1] == b
  return ((left and right) or (left and i >= 2 and seq[i - 2] == b)
          or (right and i + 2 < len(seq) and seq[i + 2] == b))


def columns_of(sid):
  """The well-covered called columns of B in one sample: counts of
  A, C, G, T, deletion; the index of the call; mixed; homopolymer."""
  run = IrmaRun(irma_dir("b", sid))
  rows = []
  for n in GENES:
    cons = run.plain(n)
    if cons is None:
      continue
    cov, al = run.coverage(n), run.alleles(n)
    for pos, (depth, base, _, dels, _) in cov.items():
      counts = [al.get(pos, {}).get(b, 0) for b in "ACGT"] + [dels]
      total = sum(counts)
      if total < MIN_DEPTH or base not in "ACGT":
        continue
      call = int(np.argmax(counts))
      if ALLELES[call] != base:
        continue
      minority = sorted(counts)[-2] / total
      rows.append(counts + [call, minority >= MIN_AMBIG,
                            homopolymer(cons, pos - 1)])
  return rows


def draw(p, call, n, rng):
  """Wrong and tied draws of n reads from each column (p: rows of
  allele shares), REPLICATES times."""
  wrong = tied = 0
  idx = np.arange(len(call))
  for _ in range(REPLICATES):
    c = rng.multinomial(n, p)
    best = c.max(axis=1)
    own = c[idx, call]
    ties = (c == best[:, None]).sum(axis=1) > 1
    wrong += int((own < best).sum())
    tied += int(((own == best) & ties).sum())
  return wrong, tied


def main():
  if len(sys.argv) != 2:
    sys.exit(__doc__)
  seed = int(sys.argv[1])
  rng = np.random.default_rng(seed)
  parts = []
  for s in samples():
    rows = columns_of(s["sample_id"])
    if rows:
      t = pd.DataFrame(rows, columns=list("ACGTD") + [
          "call", "mixed", "homopolymer"])
      t["chemistry"] = s.get("chemistry", "")
      parts.append(t)
  t = pd.concat(parts, ignore_index=True)
  counts = t[list("ACGTD")].to_numpy(dtype=float)
  p = counts / counts.sum(axis=1, keepdims=True)
  call = t.call.to_numpy()
  groups = {"all called columns": np.ones(len(t), bool),
            "clean (minority < 20%)": ~t.mixed.to_numpy(),
            "mixed (minority >= 20%)": t.mixed.to_numpy(),
            "clean, homopolymer": (~t.mixed & t.homopolymer).to_numpy(),
            "clean, not homopolymer": (~t.mixed & ~t.homopolymer).to_numpy()}
  for chem in sorted(set(t.chemistry) - {""}):
    groups[f"clean, chemistry {chem}"] = (~t.mixed
                                          & (t.chemistry == chem)).to_numpy()
  out = []
  for name, m in groups.items():
    for n in DEPTHS:
      w, ti = draw(p[m], call[m], n, rng)
      d = int(m.sum()) * REPLICATES
      out.append({"group": name, "depth": n, "columns": int(m.sum()),
                  "draws": d, "wrong": w, "tied": ti,
                  "wrong_share": w / d if d else np.nan,
                  "wrong_or_tied_share": (w + ti) / d if d else np.nan})
  o = pd.DataFrame(out)
  o["seed"] = seed
  o.to_csv(f"{tables_dir()}/full_template_depth.tsv", sep="\t",
           index=False, float_format="%.3g")
  print(o.to_string(index=False))
  plot(o)


def plot(o):
  import matplotlib
  matplotlib.use("Agg")
  import matplotlib.pyplot as plt
  from style import save_figure
  fig, ax = plt.subplots(figsize=(6.4, 4))
  for name in ("clean (minority < 20%)", "clean, homopolymer",
               "clean, not homopolymer", "mixed (minority >= 20%)"):
    g = o[o.group == name]
    ax.plot(g.depth, g.wrong_or_tied_share.clip(lower=1e-7), marker="o",
            ms=3, label=name)
  ax.set_yscale("log")
  ax.set_xlabel("5' terminal reads drawn at a column")
  ax.set_ylabel("majority not B's call (wrong or tied)")
  ax.axhline(1e-3, color="0.6", lw=0.6, ls="--")
  ax.axhline(1e-4, color="0.6", lw=0.6, ls=":")
  ax.legend(fontsize=7)
  save_figure(fig, figures_dir(), "full_template_depth")


if __name__ == "__main__":
  main()
