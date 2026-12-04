"""The ends of a part of a read as flucut calls them and as the mapping
calls them, paired by their place in the read.

A part written by flucut and the amplicon of the mapping which is the
same stretch of the read have the same two physical ends: the start and
the end of the stretch. Each is compared with itself, whatever side each
method takes it for: flucut puts the left (5', Uni12-side) end of a read
of the minus strand at the end of the read, and the mapping says from
the alignment which side of the segment each end is. The side under
which a pair is counted is the mapping's: the template says which end
of the segment it is. Both calls use the same words: the origin of the
primer of the end (terminal, internal), or no primer; flucut also calls
an end not_located, and the mapping leaves one undetermined.

The study read_classification_vs_mapping pairs the ends of its stored
tables with these functions too.
"""

from dataclasses import dataclass

from amplicon_classifier.flucut_classes import place_of_distance
from amplicon_classifier.table import TableEnd, TableUnit

from .flucut_tags import flucut_end, flucut_sides_in_read_order


@dataclass
class EndPair:
    side: str                # left or right, of the template (mapping)
    flucut_side: str         # the side flucut takes the end for
    flucut_primer: str | None    # fl, fr, ff (flucut's tag)
    flucut_call: str         # terminal, internal, not_located, no primer
    flucut_position: tuple | None   # (reference, position, reverse)
    mapping: TableEnd
    mapping_call: str


def paired_ends(part: dict, unit: TableUnit, trimmed: bool = False
                ) -> list[EndPair]:
    """The two ends of a part of flucut (see flucut_tags.parse_part())
    and of the amplicon of the mapping of the same stretch of the read,
    the start of the read first.

    `trimmed`: the mapping is of the reads written by flucut, whose
    primers are gone; an end where flucut found a primer is then judged
    by where its template begins (terminal within the terminal window,
    see amplicon_classifier.flucut_classes), an end without one is not
    judged (no primer)."""
    pairs = []
    sides = flucut_sides_in_read_order(part)
    for flucut_side, end in zip(sides, unit.ends_in_read_order):
        primer, call, position = flucut_end(part, flucut_side)
        truth = end.call
        if trimmed:
            truth = place_of_distance(end.distance) if primer \
                else "no primer"
        pairs.append(EndPair(end.side, flucut_side, primer, call, position,
                             end, truth))
    return pairs


def flucut_ends(part: dict) -> list[tuple[str, str | None, str]]:
    """The ends of a part flucut wrote, without a mapping to pair them
    with: (side flucut takes it for, primer tag, call), the start of the
    read first."""
    out = []
    for side in flucut_sides_in_read_order(part):
        primer, call, _ = flucut_end(part, side)
        out.append((side, primer, call))
    return out
