"""The consensus of one segment of one simulated sample, scored against
the truth (the segment of the full genome).

The consensus is aligned with the truth (global, free end gaps; N and
IUPAC codes match their bases). Only the inside of the segment is scored:
the 12 bases of the 5' end and the 13 of the 3' end are left out (the
reads have no primers there). A truth position the consensus does not
reach (before its first or after its last aligned base) is "not reached"
and is no error.
"""

from alignment import IUPAC, project

LEFT, RIGHT = 12, 13   # bases left out at the ends
JUNCTION_WINDOW = 60   # columns inside the deleted stretch, from its ends
ERRORS = ("deleted", "other base", "mixed without the full base")


def outcome(y, truth, di=None):
  """What the consensus says at a truth position: y is its character
  there ("-" where the consensus has a gap, None where it does not
  reach). truth is the base of the full genome, di that of the genome
  with the deletion (None if it has no substitution there)."""
  if y is None:
    return "not reached"
  if y == "-":
    return "deleted"
  if y == "N":
    return "N"
  if y == truth:
    return "full base"
  if di is not None and y == di:
    return "DI base"
  bases = IUPAC.get(y, "")
  if len(bases) > 1:
    if truth in bases:
      return "mixed with the full base"
    return "mixed without the full base"
  return "other base"


def assembled(cons):
  """Whether the consensus holds any base (a missing segment is None or
  all N)."""
  return bool(cons) and bool(cons.strip("N-"))


def span(cons, truth):
  """The first and last position of the truth that the consensus reaches
  (None if it has no consensus)."""
  if not assembled(cons):
    return None
  at, _ = project(truth, cons)
  return (min(at), max(at)) if at else None


def score_segment(cons, truth, deletion, subs, columns_span=None):
  """The scores of one consensus segment (None: not given).

  deletion: (first, last) of the deleted stretch, 1-based inclusive on
  the truth. subs: (position, full base, DI base) of the substitutions
  only the genome with the deletion carries.
  Returns a dict of counts, and {position: outcome} of the substitutions
  ("not assembled" for each if there is no consensus). columns_span:
  (first, last) positions scored, within the inside of the segment (see
  span(); default: the whole inside)."""
  if not assembled(cons):
    return {"assembled": False}, {p: "not assembled" for p, _, _ in subs}
  lo, hi = LEFT + 1, len(truth) - RIGHT
  if columns_span:
    lo, hi = max(lo, columns_span[0]), min(hi, columns_span[1])
  at, insertions = project(truth, cons, lo, hi)
  inserted = sum(insertions.values())
  ds, de = deletion
  counts, errors, junction = {}, 0, 0
  for i in range(lo, hi + 1):
    o = outcome(at.get(i), truth[i - 1])
    counts[o] = counts.get(o, 0) + 1
    if o in ERRORS:
      errors += 1
      junction += ds <= i <= de and min(i - ds, de - i) < JUNCTION_WINDOW
  gone = sum(at.get(i) == "-" for i in range(ds, de + 1))
  out = {
      "assembled": True,
      "columns": hi - lo + 1,
      "outside_span": len(truth) - LEFT - RIGHT - (hi - lo + 1),
      "full_base": counts.get("full base", 0),
      "other_base": counts.get("other base", 0),
      "deleted": counts.get("deleted", 0),
      "inserted": inserted,
      "n": counts.get("N", 0),
      "mixed_with_full": counts.get("mixed with the full base", 0),
      "mixed_without_full": counts.get("mixed without the full base", 0),
      "not_reached": counts.get("not reached", 0),
      "errors": errors + inserted,
      "junction_errors": junction,
      "deletion_columns_gone": gone,
      "carries_deletion": gone >= (de - ds + 1) / 2}
  return out, {p: outcome(at.get(p), a, b) for p, a, b in subs}
