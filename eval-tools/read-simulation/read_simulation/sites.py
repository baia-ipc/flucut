# (c) 2026 Giorgio Gonnella
"""Internal priming sites: where a primer anneals inside a segment.

A primer anneals where its 3' end matches the template: the last 6
bases with at most 1 mismatch, the last 2 with none, and the whole
primer with at most MAX_MISMATCHES (default 5). Both primers are looked
for in every segment: the left primer (Uni12 in influenza A) on the plus
strand, its 3' end at the right of the site (a 5' site); the right
primer (Uni13), whose reverse complement is on the plus strand, its 3'
end at the left (a 3' site). A read primed at a site starts (5') or ends
(3') with the bases of the primer, which replace those of the template.
A site is drawn with weight 2^-mismatches.
"""

import collections

from Bio.Seq import reverse_complement

from .primers import matches

# end: 5p or 3p; start: 0-based, on the plus strand of the segment;
# length: bases of the template the primer replaces; distance: bases
# between the site and the terminus of the segment at its end
Site = collections.namedtuple(
    "Site", "end segment start mismatches distance length")

MAX_MISMATCHES = 5
MIN_DISTANCE = 15      # from the terminus
MIN_BODY = 100         # template bases between the two ends of an amplicon
SEED = 6               # bases at the 3' end of the primer which must anneal
SEED_MISMATCHES = 1
ANCHOR = 2             # bases at the 3' end which must match exactly


def mismatches(primer, window):
  return sum(not matches(p, b) for p, b in zip(primer, window))


def sites_of_segment(name, seq, left_core, right_core, max_mismatches=
                     MAX_MISMATCHES, min_distance=MIN_DISTANCE):
  """The 5' and 3' sites of a segment, for the left primer without its
  tail and the right primer without its tail (both 5' to 3')."""
  n = len(seq)
  sites = []
  m = len(left_core)
  for i in range(min_distance, n - m - MIN_BODY):
    w = seq[i:i + m]
    if mismatches(left_core[-ANCHOR:], w[-ANCHOR:]) or \
       mismatches(left_core[-SEED:], w[-SEED:]) > SEED_MISMATCHES:
      continue
    d = mismatches(left_core, w)
    if d <= max_mismatches:
      sites.append(Site("5p", name, i, d, i, m))
  rc = reverse_complement(right_core)
  k = len(rc)
  for j in range(MIN_BODY, n - k - min_distance + 1):
    w = seq[j:j + k]
    if mismatches(rc[:ANCHOR], w[:ANCHOR]) or \
       mismatches(rc[:SEED], w[:SEED]) > SEED_MISMATCHES:
      continue
    d = mismatches(rc, w)
    if d <= max_mismatches:
      sites.append(Site("3p", name, j, d, n - (j + k), k))
  return sites


def draw_site(sites, rng, after=None):
  """A site of the list (weight 2^-mismatches); with <after>, only a site
  starting at or beyond that position. None if there is no site."""
  candidates = [s for s in sites if after is None or s.start >= after]
  if not candidates:
    return None
  return rng.choices(candidates,
                     weights=[2.0 ** -s.mismatches for s in candidates])[0]


def best_site(primer, seq, skip, first=False):
  """The position of seq most similar to the primer, without gaps,
  outside the first and last <skip> bases: returns (mismatches, start).
  The best position must be unique, unless <first>: the first one is then
  returned."""
  n = len(primer)
  scores = [(mismatches(primer, seq[i:i + n]), i)
            for i in range(skip, len(seq) - n - skip + 1)]
  best = min(scores)
  ties = [i for d, i in scores if d == best[0]]
  if len(ties) > 1 and not first:
    raise SystemExit("several equally good sites: %s (see --first-site)"
                     % ties)
  return best
