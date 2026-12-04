"""Flanks too short to map: at the start of a read with an internal
deletion, the few bases of the segment end between a primer and the
alignment of the rest of the read (see amplicons.py, step 3 of
docs/method.md). The flank is found by flucut's rule (see flucut_rules,
`junction_flank_bases` and the rest), so that the end is terminal where
flucut's is."""

from __future__ import annotations

from typing import TYPE_CHECKING

import edlib

from .flucut_rules import FlucutRules
from .primers import Hit, search_before

if TYPE_CHECKING:
    from .amplicons import Params

_ANY = [("N", base) for base in "ACGT"]


def _differences(bases: str, ref_seq: str, pos: int) -> int:
    """The bases of `bases` which differ from the reference read from
    `pos` on, without gaps; a position outside the reference differs."""
    return sum(1 for i, base in enumerate(bases)
               if not 0 <= pos + i < len(ref_seq) or
               ref_seq[pos + i].upper() not in (base.upper(), "N"))


def flank_errors(length: int, rules: FlucutRules) -> int:
    """The differences allowed between a flank of `length` bases and the
    template at the terminus: `junction_flank_max_differences` in its
    first `junction_flank_bases` bases, and one more in each further
    `junction_flank_bases` bases or part of them."""
    return rules.junction_flank_max_differences + \
        (length - 1) // rules.junction_flank_bases


def _distance(bases: str, target: str) -> int:
    """The edit distance of `bases` to the start of `target`, N in the
    reference matching any base."""
    if not target:
        return len(bases)
    return edlib.align(bases, target, mode="SHW", task="distance",
                       additionalEqualities=_ANY)["editDistance"]


def terminus_flank(seq: str, start: int, ends: range, ref_seq: str,
                   terminus: int, rules: FlucutRules) -> tuple[int, int]:
    """The flank at the terminus which begins at `start` of `seq`: of
    the seq[start:end], `end` in `ends`, of at least
    `junction_flank_bases` bases, which agree with the template from
    `terminus` with at most flank_errors() differences, the one with
    the fewest, and of those the longest. Returns its length and its
    differences ((0, 0) for none). flucut counts the differences base by
    base, in each start of the flank; here they are counted over the
    whole flank, an insertion or a deletion of the read as one, so that
    read errors alone do not make a flank internal."""
    best = (0, 0)
    for end in ends:
        length = end - start
        if length < rules.junction_flank_bases:
            continue
        d = _distance(seq[start:end], ref_seq[terminus:terminus + 2 * length])
        if d <= flank_errors(length, rules) and \
                (best[0] == 0 or (d, -length) < (best[1], -best[0])):
            best = (length, d)
    return best


def flank_fits_terminus(flank: str, ref_seq: str, rest_at: int,
                        at_terminus: int, rules: FlucutRules) -> bool:
    """Whether `flank`, with `at_terminus` differences from the template
    at the terminus, fits it clearly better than the reference before
    the rest of the read, which begins at `rest_at` (the best of the
    shifts by up to `junction_site_shift` bases, for indels of the
    read): by a third of its bases, and at least
    `junction_site_min_differences` (flucut's comparison, base by base).
    At a site of internal priming which looks like the terminus, the
    flank is the site itself, and fits the reference there as well."""
    n, shift = len(flank), rules.junction_site_shift
    at_site = min(_differences(flank, ref_seq, rest_at - n + s)
                  for s in range(-shift, shift + 1))
    margin = max(n // 3, rules.junction_site_min_differences)
    return at_site >= at_terminus + margin


def collinear_bases(flank: str, ref_seq: str, rest_at: int,
                    rules: FlucutRules) -> int:
    """The bases of `flank`, next to the rest of the read, which
    continue the reference from the rest, which begins at `rest_at`:
    those of the best-scoring ungapped extension of the rest into the
    flank (`junction_extend_match` for a base which agrees,
    `junction_extend_mismatch` for one which differs), shifted by up to
    `junction_site_shift` bases at the cost of a gap (flucut's
    collinear_bases())."""
    best, n = 0, len(flank)
    for shift in range(-rules.junction_site_shift,
                       rules.junction_site_shift + 1):
        score = 0 if shift == 0 else -rules.junction_extend_gap_open - \
            rules.junction_extend_gap_extend * abs(shift)
        top = 0
        for k in range(n):
            differs = _differences(flank[n - 1 - k], ref_seq,
                                   rest_at - 1 - shift - k) > 0
            score += rules.junction_extend_mismatch if differs else \
                rules.junction_extend_match
            if score > top:
                top = score
                best = max(best, k + 1)
    return best


def short_flank(seq: str, boundary: int, ref_seq: str, first_template: int,
                aligned_from: int, p: Params, hit: Hit | None = None
                ) -> tuple[Hit, int, int] | None:
    """A flank too short to be mapped, at the start of a read with an
    internal deletion: the primer `hit` (or, without one, a whole primer
    found up to `max_flank` bases before the alignment, which begins at
    `boundary` of `seq` and at `aligned_from` of the reference), then
    bases of the segment from its terminus (`first_template`) on, then,
    after at most `gap` bases clipped by the aligner, the alignment, at
    least `min_deletion` bases farther on the reference. Returns the
    primer and the interval of the reference of the flank."""
    rules = p.rules
    if hit is None:
        hit = search_before(seq, boundary, p.oligos, 0, p.max_flank, rules)
    if hit is None:
        return None
    # the flank ends where the alignment begins, or up to `gap` bases
    # before it (bases the aligner clipped), or a few bases after it
    # (bases of the flank which fit the reference there by chance)
    ends = range(max(hit.end, boundary - p.gap),
                 min(len(seq), boundary + rules.junction_site_shift) + 1)
    flank, at_terminus = terminus_flank(seq, hit.end, ends, ref_seq,
                                        first_template, rules)
    if flank == 0:
        return None
    rest = hit.end + flank
    rest_at = aligned_from - (boundary - rest)
    # at a site of internal priming which looks like the terminus, the
    # read runs on from the rest into the flank along the reference
    collinear = collinear_bases(seq[hit.end:rest], ref_seq, rest_at, rules)
    if collinear >= rules.junction_collinear_bases and \
            flank - collinear < rules.junction_flank_bases:
        return None
    if rest_at - (first_template + flank) < p.min_deletion or \
            not flank_fits_terminus(seq[hit.end:rest], ref_seq, rest_at,
                                    at_terminus, rules):
        return None
    return hit, first_template, first_template + flank
