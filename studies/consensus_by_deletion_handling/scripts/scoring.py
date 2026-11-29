"""The consensus of one arm of one simulated sample, scored against the
truth (the segment of the full genome).

The amended consensus of the segment with the deletion is aligned with
the truth (global, free end gaps; N and IUPAC codes match their bases).
Only the inside of the segment is scored: the 12 bases of the 5' and the
13 of the 3' terminus lie under the primers.
"""

import os

from irma_before_after.align import IUPAC, columns  # noqa: E402
from check_orfs import main_orf  # noqa: E402
from irma_before_after.irma_output import IrmaRun  # noqa: E402

LEFT, RIGHT = 12, 13   # bases under the primers
JUNCTION_WINDOW = 60   # columns inside the deleted stretch, from its ends
SLACK_AA = 10


def outcome(y, truth, di=None):
  """What the consensus says at a truth position: y is its character
  there (None where the consensus does not reach)."""
  if y is None:
    return "not reached"
  if y == "-":
    return "deleted"
  if y == "N":
    return "N"
  bases = IUPAC.get(y, "")
  if y == truth:
    return "full base"
  if di is not None and y == di:
    return "DI base"
  if len(bases) > 1:
    if truth in bases:
      return "mixed with the full base"
    return "mixed without the full base"
  return "other base"


def frame(seq, truth_aa):
  """The main reading frame of seq against the truth's length."""
  seq = seq.upper().replace("-", "")
  orf = main_orf(seq)
  if orf is None:
    return "no start", 0
  _, prot, stop = orf
  if len(prot) >= truth_aa - SLACK_AA:
    return "full", len(prot)
  return ("stop" if stop else "open"), len(prot)


def score(irma_dir, number, truth, deletion, second, subs):
  """One arm: a dict of counts, and the outcome at each DI-specific
  substitution (position, full base, DI base) -> outcome.
  deletion and second are 1-based inclusive stretches of the truth
  (second None if the sample has none)."""
  run = IrmaRun(irma_dir)
  cons = run.amended(number) if os.path.isdir(irma_dir) else None
  out = {"assembled": cons is not None}
  if cons is None:
    return out, {p: "not assembled" for p, _, _ in subs}
  at = {}       # truth position -> consensus character
  inserted = []
  first = last = None
  cols = columns(truth, cons)
  for i, j, x, y in cols:
    if j is not None and i is not None:
      first = i if first is None else first
      last = i
  lo, hi = LEFT + 1, len(truth) - RIGHT
  prev = None   # the last truth position passed
  for i, j, x, y in cols:
    if i is not None:
      prev = i
      if first is not None and first <= i <= last:
        at[i] = y if j is not None else "-"
    elif prev is not None and lo <= prev < hi and prev < last:
      inserted.append(j)
  counts = {}
  ds, de = deletion
  junction = errors = 0
  for i in range(lo, hi + 1):
    o = outcome(at.get(i), truth[i - 1])
    counts[o] = counts.get(o, 0) + 1
    if o in ("deleted", "other base", "mixed without the full base"):
      errors += 1
      near = ds <= i <= de and min(i - ds, de - i) < JUNCTION_WINDOW
      junction += near
  out.update({
      "columns": hi - lo + 1,
      "full_base": counts.get("full base", 0),
      "other_base": counts.get("other base", 0),
      "deleted": counts.get("deleted", 0),
      "inserted": len(inserted),
      "n": counts.get("N", 0),
      "mixed_with_full": counts.get("mixed with the full base", 0),
      "mixed_without_full": counts.get("mixed without the full base", 0),
      "not_reached": counts.get("not reached", 0),
      "errors": errors + len(inserted),
      "junction_errors": junction})
  if second is not None:
    s2, e2 = second
    gone = sum(at.get(i) == "-" for i in range(s2, e2 + 1))
    out["second_deletion_in_consensus"] = gone >= (e2 - s2 + 1) / 2
  truth_orf = main_orf(truth)
  out["frame"], out["protein_aa"] = frame(cons, len(truth_orf[1]))
  pos = {p: outcome(at.get(p), a, b) for p, a, b in subs}
  return out, pos
