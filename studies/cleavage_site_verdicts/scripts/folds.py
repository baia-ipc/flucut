"""Splitting the samples for fitting and evaluation.

The errors at the cleavage site cluster by sequencing run: the chemistry
is a property of the flow cell, and a run which fails tends to fail in
more than one barcode. A split which puts barcodes of the same run on
both sides therefore evaluates a rule on samples it has already seen in
all but name. Every split here keeps a run whole.
"""

import numpy as np


def runs_of(samples) -> tuple[list[str], dict]:
  """The runs, in a fixed order, and which of them hold a sample the
  rule has to catch."""
  runs = sorted(set(samples.run))
  positive = {r: bool(samples.frameshifted[samples.run == r].any())
              for r in runs}
  return runs, positive


def leave_one_run_out(samples):
  """One fold per run: fit without it, evaluate on it. Deterministic, and
  the split that uses the most samples for fitting."""
  runs, _ = runs_of(samples)
  for run in runs:
    test = samples.run == run
    yield run, ~test, test


def grouped_kfold(samples, k: int, seed: int):
  """<k> folds of whole runs, the runs shuffled with a fixed seed and the
  runs holding a sample to catch dealt out first, so that every fold has
  some of them."""
  runs, positive = runs_of(samples)
  rng = np.random.default_rng(seed)
  pos = [r for r in runs if positive[r]]
  neg = [r for r in runs if not positive[r]]
  rng.shuffle(pos)
  rng.shuffle(neg)
  parts = [[] for _ in range(k)]
  for i, run in enumerate(pos + neg):
    parts[i % k].append(run)
  for i, part in enumerate(parts, start=1):
    test = np.isin(samples.run, sorted(part))
    yield f"fold {i}", ~test, test


def holdout(samples, every: int):
  """One split into a fitting part and an evaluation part, whole runs,
  without a random number: the runs are sorted by name within the ones
  which hold a sample to catch and the ones which do not, and every
  <every>th of each goes to the evaluation part. Both parts therefore
  hold runs of both kinds, and the split is the same on every run."""
  runs, positive = runs_of(samples)
  held = []
  for group in (True, False):
    chosen = [r for r in runs if positive[r] == group]
    held += chosen[::every]
  test = np.isin(samples.run, sorted(held))
  return ~test, test, sorted(held)
