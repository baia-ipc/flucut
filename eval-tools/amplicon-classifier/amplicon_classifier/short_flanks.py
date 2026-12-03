"""Flanks too short to map: at the start of a read with an internal
deletion, the few bases of the segment end between a primer and the
alignment of the rest of the read (see amplicons.py, step 3 of
docs/method.md)."""

from __future__ import annotations

from typing import TYPE_CHECKING

import edlib

from .primers import Hit, search_before

if TYPE_CHECKING:
    from .amplicons import Params

_ANY = [("N", base) for base in "ACGT"]


def flank_errors(length: int) -> int:
    """Differences allowed between a short flank and the segment end: a
    fifth of its bases, but fewer for the shortest, which would otherwise
    fit the 20 or so positions searched by chance."""
    if length >= 12:
        return length // 5
    return 1 if length >= 9 else 0


def short_flank(seq: str, boundary: int, ref_seq: str, first_template: int,
                aligned_from: int, p: Params
                ) -> tuple[Hit, int, int] | None:
    """A flank too short to be mapped, at the start of a read with an
    internal deletion: a primer some bases before the alignment (at
    `boundary` of `seq`, from `aligned_from` of the reference), and the
    bases between them at the terminus of the segment (`first_template`),
    at least `min_deletion` bases before the alignment. Returns the
    primer and the interval of the reference of those bases."""
    low, high = p.short_flank
    hit = search_before(seq, boundary, p.oligos, low, high, p.rules)
    if hit is None:
        return None
    flank = seq[hit.end:boundary]
    # a reference without its terminus can lack more bases of the segment
    # end: up to 8 bases of the flank may lie before its first base
    start = first_template - 8
    pad = max(0, -start)
    target = "N" * pad + ref_seq[max(0, start):
                                 first_template + len(flank) + 8]
    found = edlib.align(flank, target, mode="HW", task="locations",
                        k=flank_errors(len(flank)),
                        additionalEqualities=_ANY)
    if found["editDistance"] < 0:
        return None
    a, b = found["locations"][0]
    if aligned_from - (start + b + 1) < p.min_deletion:
        return None
    return hit, max(0, start + a), start + b + 1
