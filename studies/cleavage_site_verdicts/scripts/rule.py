"""The cleavage-site rule, and the fitting of its three thresholds.

flucut calls a reading of the cleavage site *firm* when enough reads
reach the site, enough of them agree there, enough of them agree in the
two control windows beside it, and the majority reads as the sample's own
haemagglutinin reference does. The first three are numbers, given in the
settings file; the fourth is a condition and is not fitted.

This module applies the rule to the table of samples and fits the three
numbers on a part of it, so that the fitting and the evaluation can be
kept apart.
"""

import numpy as np

from studylib.tables import as_float, as_int

FIRM, CONFIRM, TOO_FEW = 0, 1, 2
VERDICT_NAMES = ("firm", "confirm", "too few reads")


def grid(conf: dict) -> tuple:
  """The three lists of candidate thresholds, from the settings."""
  g = conf["grid"]
  return (list(g["min_reads"]), span(g["min_support"]),
          span(g["min_control_support"]))


def span(limits: dict) -> np.ndarray:
  """The values from `first` to `last` in steps of `step`."""
  step = float(limits["step"])
  return np.round(np.arange(float(limits["first"]),
                            float(limits["last"]) + step / 2, step), 10)


class Samples:
  """The columns of the rule, as arrays, for one set of samples."""

  def __init__(self, rows: list[dict], frameshift: str = "",
               extra_bases: str = ""):
    self.rows = list(rows)
    self.frameshift_column = frameshift
    self.extra_bases_column = extra_bases
    self.reads = np.array([as_int(r.get("fc_reads")) for r in self.rows])
    self.support = np.array([as_float(r.get("fc_support"))
                             for r in self.rows])
    self.control = np.array([as_float(r.get("fc_control_support"))
                             for r in self.rows])
    self.control_reads = np.array([as_int(r.get("fc_control_reads"))
                                   for r in self.rows])
    self.disagrees = np.array(
        [str(r.get("fc_disagrees_with_reference", "")).lower()
         in ("yes", "true", "1") for r in self.rows])
    self.run = np.array([r.get("run", "") or r.get("sample", "")
                         for r in self.rows])
    # the sample the rule has to catch: the consensus reads HA1 and HA2
    # in different frames at the site
    self.frameshifted = self._label(frameshift)
    # the wider label: the consensus carries bases the reads do not,
    # whether or not that shifts the frame
    self.consensus_wrong = self._label(extra_bases)

  def _label(self, column: str) -> np.ndarray:
    if not column:
      return np.zeros(len(self.rows), bool)
    return np.array([as_int(r.get(column)) != 0 for r in self.rows])

  def __len__(self) -> int:
    return len(self.rows)

  def subset(self, mask) -> "Samples":
    return Samples([r for r, m in zip(self.rows, mask) if m],
                   self.frameshift_column, self.extra_bases_column)

  def verdicts(self, thresholds) -> np.ndarray:
    """The verdict of each sample under <thresholds>."""
    min_reads, min_support, min_control = thresholds
    out = np.full(len(self), CONFIRM)
    weak_control = (self.control_reads > 0) & (self.control < min_control)
    firm = (~self.disagrees & ~weak_control
            & (self.support >= min_support))
    out[firm] = FIRM
    out[self.reads < min_reads] = TOO_FEW
    return out

  def firm(self, thresholds) -> np.ndarray:
    return self.verdicts(thresholds) == FIRM


def performance(samples: Samples, thresholds,
                label: str = "frameshifted") -> dict:
  """How a rule does on a set of samples.

  caught     the share of the samples it has to catch that it does not
             call firm; the sensitivity of the rule
  firm_rate  the share of the other samples it does call firm; what the
             rule costs a laboratory whose samples are sound
  """
  y = getattr(samples, label)
  firm = samples.firm(thresholds)
  verdicts = samples.verdicts(thresholds)
  n_pos, n_neg = int(y.sum()), int((~y).sum())
  caught = int((~firm & y).sum())
  firm_neg = int((firm & ~y).sum())
  return {
      "n": len(samples), "positives": n_pos, "negatives": n_neg,
      "caught": caught,
      "sensitivity": caught / n_pos if n_pos else float("nan"),
      "firm_negatives": firm_neg,
      "firm_rate": firm_neg / n_neg if n_neg else float("nan"),
      "firm": int((verdicts == FIRM).sum()),
      "confirm": int((verdicts == CONFIRM).sum()),
      "too_few": int((verdicts == TOO_FEW).sum()),
  }


def fit(samples: Samples, candidates, shipped,
        label: str = "frameshifted") -> tuple:
  """The thresholds fitted on <samples>, searched over <candidates>.

  The rule has two costs which pull against each other: a sample whose
  consensus is wrong and which is called firm is a wrong pathotype
  reported without a warning, and a sound sample which is not called firm
  is work a laboratory does for nothing. The fit maximises

      sensitivity + specificity - 1

  over the three thresholds, which weighs one missed sample against one
  needless confirmation in proportion to how many of each there are.

  The three thresholds are not jointly identified: several triples
  usually reach the same value, because a sample can be kept from firm by
  any of them. Among those the least restrictive is taken - the smallest
  read count first, then the smallest support, then the smallest control
  support - so that the result does not depend on the order the grid is
  walked. How many triples were tied is returned beside the chosen one,
  because that number is itself worth reporting.
  """
  reads_grid, support_grid, control_grid = candidates
  y = getattr(samples, label)
  n_pos, n_neg = int(y.sum()), int((~y).sum())
  if len(samples) == 0 or n_pos == 0 or n_neg == 0:
    return shipped, {"tied": 0, "score": float("nan")}
  best_score, best, tied = None, None, 0
  for min_reads in reads_grid:
    enough = samples.reads >= min_reads
    for min_control in control_grid:
      weak = (samples.control_reads > 0) & (samples.control < min_control)
      base = enough & ~samples.disagrees & ~weak
      # firm(S) = base & (support >= S), for every S of the grid at once
      firm = base[None, :] & (samples.support[None, :]
                              >= support_grid[:, None])
      caught = (~firm & y[None, :]).sum(axis=1)
      firm_neg = (firm & ~y[None, :]).sum(axis=1)
      score = caught / n_pos + firm_neg / n_neg - 1.0
      for i, min_support in enumerate(support_grid):
        s = round(float(score[i]), 12)
        candidate = (min_reads, float(min_support), float(min_control))
        if best_score is None or s > best_score:
          best_score, tied, best = s, 1, candidate
        elif s == best_score:
          tied += 1
          if candidate < best:    # the least restrictive of the tied
            best = candidate
  return best, {"tied": tied, "score": best_score}
