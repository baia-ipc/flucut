"""Position-by-position differences between the consensus of two IRMA
runs of the same sample (arm A, arm B).

The plain consensus of the two runs (A_<gene>*.fasta, called bases only)
are aligned globally; this gives the columns. In each column the amended
consensus of each run (same coordinates as its plain consensus) tells
what IRMA finally reported.

Kinds of difference, from the amended consensus:
  support_lost       a base in A, N in B
  support_gained     N in A, a base in B
  ambiguity_appeared a base in A, an IUPAC code (not N) in B
  ambiguity_gone     an IUPAC code in A, a base in B
  ambiguity_changed  two different IUPAC codes
  substitution       two different called bases (A, C, G, T)
  indel              a base on one side, a gap on the other, inside
  long_indel         the same, in a run of at least LONG_INDEL columns with
                     the gap on the same side: one consensus follows an
                     internal deletion (a DI genome) that the other does
                     not
  length             the same at an end of the segment (one run longer)
A column where only the plain consensus differs (both amended masked
the same way) has kind "plain_only".
"""

from irma_before_after.align import columns

BASES = set("ACGT")
LONG_INDEL = 20


def kind_of(a, b):
  """The kind of difference of two amended characters (None if equal)."""
  if a == b:
    return None
  if a == "-" or b == "-":
    return "indel"
  if a in BASES and b in BASES:
    return "substitution"
  if b == "N":
    return "support_lost"
  if a == "N":
    return "support_gained"
  if a in BASES:
    return "ambiguity_appeared"
  if b in BASES:
    return "ambiguity_gone"
  return "ambiguity_changed"


def _amended_at(plain, amended):
  """Plain position -> amended character (the two are aligned if their
  lengths differ)."""
  if len(plain) == len(amended):
    return {i + 1: c for i, c in enumerate(amended)}
  out = {}
  for i, j, x, y in columns(amended, plain):
    if j is not None:
      out[j] = x
  return out


def compare_segment(plain_a, amended_a, plain_b, amended_b):
  """The differing columns of one segment: dicts with the positions in
  the plain consensus of A and B (pos_a, pos_b; None at a gap, and
  near_a, near_b: the closest position at a gap), the
  plain and amended characters of both, and the kind."""
  am_a = _amended_at(plain_a, amended_a)
  am_b = _amended_at(plain_b, amended_b)
  cols = columns(plain_a, plain_b)
  # the columns before the first and after the last column with a base
  # on both sides are length differences
  both = [k for k, (i, j, _, _) in enumerate(cols)
          if i is not None and j is not None]
  first, last = (both[0], both[-1]) if both else (len(cols), -1)
  near_a = _nearest([c[0] for c in cols])
  near_b = _nearest([c[1] for c in cols])
  out = []
  for k, (i, j, x, y) in enumerate(cols):
    a = am_a.get(i, "-") if i is not None else "-"
    b = am_b.get(j, "-") if j is not None else "-"
    kind = kind_of(a, b)
    if kind == "indel" and (k < first or k > last):
      kind = "length"
    if kind is None and x != y:
      kind = "plain_only"
    if kind is None:
      continue
    out.append({"pos_a": i, "pos_b": j, "near_a": near_a[k],
                "near_b": near_b[k], "plain_a": x, "plain_b": y,
                "amended_a": a, "amended_b": b, "kind": kind,
                "plain_differs": x != y, "column": k,
                "end": ("5'" if k < first else "3'" if k > last else "")})
  _mark_long_indels(out)
  return out


def _mark_long_indels(rows):
  """Runs of adjacent indel columns with the gap on the same side, of
  LONG_INDEL columns or more, become long_indel; each row of the run
  gets its length (indel_run)."""
  i = 0
  while i < len(rows):
    r = rows[i]
    if r["kind"] != "indel":
      i += 1
      continue
    side = r["pos_a"] is None
    j = i
    while (j + 1 < len(rows) and rows[j + 1]["kind"] == "indel"
           and (rows[j + 1]["pos_a"] is None) == side
           and rows[j + 1]["column"] == rows[j]["column"] + 1):
      j += 1
    n = j - i + 1
    for k in range(i, j + 1):
      rows[k]["indel_run"] = n
      rows[k]["run_start"] = rows[i]["column"]
      if n >= LONG_INDEL:
        rows[k]["kind"] = "long_indel"
    i = j + 1


def _nearest(positions):
  """For each column, its position, or at a gap the closest position of
  the same sequence (the previous one; the next one at the start)."""
  out, last = [], None
  for p in positions:
    last = p if p is not None else last
    out.append(last)
  first = next((p for p in positions if p is not None), None)
  return [first if p is None else p for p in out]


def count_plain(plain_a, plain_b):
  """Differences of the plain consensus alone: substitutions, indel
  columns inside, columns beyond the shorter one at the ends."""
  cols = columns(plain_a, plain_b)
  both = [k for k, (i, j, _, _) in enumerate(cols)
          if i is not None and j is not None]
  first, last = (both[0], both[-1]) if both else (len(cols), -1)
  n = {"substitution": 0, "indel": 0, "length": 0}
  for k, (i, j, x, y) in enumerate(cols):
    if x == y:
      continue
    if x == "-" or y == "-":
      n["length" if k < first or k > last else "indel"] += 1
    else:
      n["substitution"] += 1
  return n
