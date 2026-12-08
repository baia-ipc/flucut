"""Scores of a call against a truth: the counts, the rates and the
outcome of one subtype or marker call. Pure functions, no files.

For a class c (terminal ends, internal priming ends, one marker value):

- TP: the truth is c and the call is c;
- FP: the call is c and the truth is not c (a wrong value, for a marker);
- FN: the truth is c and the call is not c (no call, or another one);
- TPR (recall): TP / (TP + FN);  FPR: FP / (FP + TN);
  precision: TP / (TP + FP).

A rate whose denominator is zero is None.
"""

NOT_PLACEABLE = "not placeable"


def ratio(part, whole):
  return part / whole if whole else None


def rates(tp, fp, fn, tn=None):
  """TPR, FPR (None without `tn`) and precision of the counts."""
  return {"tpr": ratio(tp, tp + fn),
          "fpr": None if tn is None else ratio(fp, fp + tn),
          "precision": ratio(tp, tp + fp)}


def subtype_outcome(expected, called):
  """correct, wrong or not located (flucut names no subtype). An empty
  expected value has no truth: not scored."""
  if not expected:
    return "no truth"
  if not called:
    return "not located"
  return "correct" if called == expected else "wrong"


def positions(truth):
  """The residues allowed at each position of a truth: 'Q[HR]G' gives
  ['Q', 'HR', 'G']."""
  out, i = [], 0
  while i < len(truth):
    if truth[i] == "[":
      j = truth.index("]", i)
      out.append(truth[i + 1:j])
      i = j + 1
    else:
      out.append(truth[i])
      i += 1
  return out


def value_matches(truth, value):
  """The value is the truth; the truth may allow several residues at a
  position ('[EK]': a mixture the consensus carries)."""
  allowed = positions(truth)
  return len(allowed) == len(value) and all(
      v in a for v, a in zip(value, allowed))


def marker_outcome(truth, value, verdict, reported_verdicts):
  """TP (the value flucut reports is the truth), FP (it reports another
  value), FN (the truth has a value and flucut reports none: its verdict
  is not a reported one, or it has no value) or no truth (the truth has no
  value there, whatever flucut says)."""
  if truth in ("", NOT_PLACEABLE):
    return "no truth"
  if verdict not in reported_verdicts or not value:
    return "FN"
  return "TP" if value_matches(truth, value) else "FP"


def count_outcomes(outcomes):
  """{'TP': n, 'FP': n, 'FN': n} of marker outcomes (no truth left out)."""
  return {k: sum(1 for o in outcomes if o == k) for k in ("TP", "FP", "FN")}


def marker_rates(counts):
  """Of the samples whose truth has a value: the share read correctly
  (TP / all), and the precision of the values reported."""
  total = counts["TP"] + counts["FP"] + counts["FN"]
  return {"correct_share": ratio(counts["TP"], total),
          "precision": ratio(counts["TP"], counts["TP"] + counts["FP"])}
