"""Reads without an alignment: the primers at their two ends, and the
category flucut would give them (placed on no segment)."""

from __future__ import annotations

from dataclasses import dataclass
from typing import TYPE_CHECKING

from .primers import N_CONTROLS, PRIMER_LEN, Hit, find
from .references import Reference
from .seqio import revcomp

if TYPE_CHECKING:
    from .amplicons import Params

# a complete amplicon placed on no segment is "of the length of a
# segment" within this many bases of the template of a reference (and
# nearer to it than to the reference of any other segment), as flucut
# decides it (read-cover.c)
SEGMENT_LENGTH_SLACK = 80
# the primer of a read without an alignment is searched in this many
# bases at each of its ends (adapters and barcodes come before it)
READ_END = 100



def _search_start(seq: str, control: int | None = None) -> Hit | None:
    """The primer at the start of `seq`."""
    return find(seq, 0, READ_END + PRIMER_LEN, control=control)


@dataclass
class Unmapped:
    """A read without an alignment: the primers at its two ends, its
    category (flucut's: unplaced_amplicon or unplaced_fragment) and what
    the primers say of it (`kind`)."""
    kind: str                # dimer, offtarget, one_primer, no_primer
    category: str            # unplaced_amplicon, unplaced_fragment
    template_len: int
    start: Hit | None
    end: Hit | None
    controls: tuple          # hits of each control at the two ends
    template: str            # after a 12 primer, oriented from it ("")


def of_segment_length(length: int, references: list[Reference]) -> bool:
    """Whether a template of `length` bases between two primers has the
    length of one segment: within SEGMENT_LENGTH_SLACK bases of the
    template of a reference, and nearer to it than to the reference of
    any other segment."""
    by_segment: dict = {}
    for ref in references:
        d = abs(length - (ref.last_template - ref.first_template + 1))
        key = ref.segment if ref.segment is not None else ref.name
        by_segment[key] = min(d, by_segment.get(key, d))
    ranked = sorted(by_segment.values())
    return bool(ranked) and ranked[0] <= SEGMENT_LENGTH_SLACK and (
        len(ranked) == 1 or ranked[0] < ranked[1])


def classify_unmapped(seq: str, p: Params,
                      references: list[Reference]) -> Unmapped:
    rc = revcomp(seq)
    start = _search_start(seq)
    end = _search_start(rc)
    controls = tuple(sum(
        _search_start(s, i) is not None
        for s in (seq, rc)) for i in range(N_CONTROLS))
    n = len(seq)
    if start and end:
        length = n - start.end - end.end
        kind = "dimer" if length < p.min_aligned else "offtarget"
    else:
        length = n - (start.end if start else 0) - (end.end if end else 0)
        kind = "one_primer" if start or end else "no_primer"
    category = "unplaced_amplicon" if start and end and length > 0 and \
        of_segment_length(length, references) else "unplaced_fragment"
    template = ""
    if start and start.oligo.kind == "12":
        template = seq[start.end:n - (end.end if end else 0)]
    elif end and end.oligo.kind == "12":
        template = rc[end.end:n - (start.end if start else 0)]
    return Unmapped(kind, category, max(0, length), start, end, controls,
                    template)
