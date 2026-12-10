# (c) 2026 Giorgio Gonnella
"""One simulated amplicon with the truth of its ends.

An amplicon is its left primer, the template between the primers and
its right primer, as the molecule is before sequencing. Its primers are
at the termini of the segment or, with a site, inside it (see sites.py).
It may be a primer dimer, may start or end inside a primer, or may be
broken in the middle.
"""

import collections

from .primers import resolve

# the origin of an end and the category of a read, as flucut names them
TERMINAL = "terminal"
INTERNAL = "internal"
NO_PRIMER = "no primer"
TERMINAL_5P = "terminal_5p"
INTERNAL_5P = "internal_5p"
INTERNAL_3P = "internal_3p"
FRAGMENT = "fragment"
UNPLACED_FRAGMENT = "unplaced_fragment"
# primer bases an end must keep to count as having a primer
MIN_KEPT = 6

# end: 5p or 3p; origin: terminal, internal or no primer; site: the site
# (None at a terminus); tail: the tail of its primer; kept: primer bases
# (those not of the tail) left in the amplicon
End = collections.namedtuple("End", "end origin site tail kept")
Amplicon = collections.namedtuple("Amplicon", "seq labels kind category ends")


def read_category(left, right, dimer):
  """The category flucut gives a read from the origin of its ends."""
  if dimer:
    return UNPLACED_FRAGMENT
  if left == INTERNAL:
    return INTERNAL_5P
  if right == INTERNAL:
    return INTERNAL_3P
  return TERMINAL_5P if left == TERMINAL else FRAGMENT


def ends_of(labels, pair, site5, site3, dimer):
  """The two ends of an amplicon (5p, 3p) from its labels: the primer
  bases (p, i) before the first and after the last template base. A
  primer dimer has no template: its ends have no primer."""
  if dimer:
    return [End("5p", NO_PRIMER, None, pair.left_tail, 0),
            End("3p", NO_PRIMER, None, pair.right_tail, 0)]
  if "T" in labels:
    parts = labels[:labels.index("T")], labels[labels.rindex("T") + 1:]
  else:
    parts = "", ""
  ends = []
  for end, part, site, tail in (("5p", parts[0], site5, pair.left_tail),
                                ("3p", parts[1], site3, pair.right_tail)):
    kept = part.count("p") + part.count("i")
    origin = NO_PRIMER if kept < MIN_KEPT else \
        (INTERNAL if site else TERMINAL)
    ends.append(End(end, origin, site, tail, kept))
  return ends


def amplicon(seq, pair, rng, site5=None, site3=None, wrong_pair=None,
             wrong_pair_share=0.0, broken_share=0.05):
  """An amplicon of the segment <seq>, as an Amplicon: full, or started
  at <site5> and ended at <site3> (the bases of the primer replace those
  of the template), or primed at the terminus by the pair of other
  segments (<wrong_pair>, a share), or a primer dimer; possibly with a
  start or an end inside a primer, or broken in the middle."""
  p12 = resolve(pair.left, rng)
  right, right_labels = pair.right, pair.right_labels
  start, end = pair.left_len, len(seq) - pair.right_len
  left_labels = pair.left_labels
  kind, dimer = "full", False
  # (drawn only where there is a pair of other segments)
  wrong = wrong_pair_share > 0 and wrong_pair is not None and \
      rng.random() < wrong_pair_share
  if wrong:
    kind = "wrong_pair"
    p12 = resolve(wrong_pair.left, rng)
    left_labels = "i" * len(p12)
    right, right_labels = wrong_pair.right, "i" * len(wrong_pair.right)
    site5 = site3 = None
  else:
    if site5:
      kind = "internal"
      start = site5.start + site5.length
      left_labels = "t" * len(pair.left_tail) + "i" * (len(pair.left) -
                                                      len(pair.left_tail))
    if site3:
      kind = "internal"
      end = site3.start
      right_labels = "i" * (len(pair.right) - len(pair.right_tail)) + \
          "t" * len(pair.right_tail)
    if kind == "full" and rng.random() < 0.01:
      kind, dimer = "dimer", True
  body = "" if dimer else seq[start:end]
  amp = p12 + body + right
  labels = left_labels + "T" * len(body) + right_labels
  r = rng.random()
  if r < 0.1:
    cut = rng.randint(1, 8)
    amp, labels = amp[cut:], labels[cut:]
  elif r < 0.2:
    cut = rng.randint(1, 15)
    amp, labels = amp[:-cut], labels[:-cut]
  elif r < 0.2 + broken_share and not dimer:
    cut = rng.randint(len(amp) // 4, 3 * len(amp) // 4)
    if rng.random() < 0.5:
      amp, labels = amp[:cut], labels[:cut]
    else:
      amp, labels = amp[cut:], labels[cut:]
    kind = "broken" if kind == "full" else kind + "_broken"
  ends = ends_of(labels, pair, site5, site3, dimer)
  return Amplicon(amp, labels, kind,
                  read_category(ends[0].origin, ends[1].origin, dimer), ends)


def add_errors(seq, labels, rate, rng):
  """Substitutions, insertions and deletions at the given total rate
  (40%, 30%, 30%); an inserted base takes the label of the base after
  it."""
  out, out_labels = [], []
  for c, lab in zip(seq, labels):
    r = rng.random()
    if r < rate * 0.4:
      out.append(rng.choice([b for b in "ACGT" if b != c]))
      out_labels.append(lab)
    elif r < rate * 0.7:
      out.append(rng.choice("ACGT"))
      out_labels.append(lab)
      out.append(c)
      out_labels.append(lab)
    elif r < rate:
      continue
    else:
      out.append(c)
      out_labels.append(lab)
  return "".join(out), "".join(out_labels)
