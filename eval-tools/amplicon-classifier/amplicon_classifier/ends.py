"""The call of one end of an amplicon, from its alignment and the read
bases outside it.

The end is seen from outside the read: `seq` is the read oriented so
that the end lies at its start, and the reference is oriented alike.
The alignment gives the place: the first template base and its distance
from the conserved terminus. The primer is searched in the unaligned
bases before the alignment and in a primer length of the aligned ones
(at a terminus, and at a priming site in part, the primer matches the
reference and is aligned).
"""

from dataclasses import dataclass
from typing import Callable

from .flucut_classes import UNDETERMINED, place_of_distance
from .primers import PRIMER_LEN, Hit, Oligo, distance, find

# template bases the aligner may leave unaligned next to the primer;
# a primer farther from the alignment has its template not aligned
CLIP_SLACK = 5
# a primer cut short at the end of a read keeps at least this many
# bases (as in the simulated reads): at a terminus they are aligned, and
# elsewhere they cannot be told from other bases, which leaves the end
# undetermined
MIN_PRIMER = 6


@dataclass
class EndCall:
    hit: Hit | None
    origin: str | None       # terminal, internal, not_located,
    #                          undetermined; None: no primer
    pos: int                 # first template base, oriented reference
    q: int                   # the same in the oriented read
    distance: int            # from the terminus (oriented)


def call_end(seq: str, lo: int, q0: int, place: Callable[[int], int],
             terminus: int, oligo: Oligo, at_read_end: bool) -> EndCall:
    """The call of the end whose alignment begins at `q0` of `seq`;
    `lo`: where the read bases free of other alignments begin (0 at the
    end of the read); `place(q)`: the reference position of read base
    `q`; `terminus`: the first template base of the reference, whose
    conserved terminus is that of `oligo`."""
    near = find(seq, max(lo, q0 - CLIP_SLACK - PRIMER_LEN), q0 + PRIMER_LEN)
    if near is not None and near.end >= q0 - CLIP_SLACK:
        # the read bases between the primer and the alignment are
        # template: the template begins that many bases farther out
        q = near.end
        pos = place(q) if q >= q0 else place(q0) - (q0 - q)
        return EndCall(near, place_of_distance(pos - terminus), pos, q,
                       pos - terminus)
    pos = place(q0)
    covered = terminus - pos
    if covered >= MIN_PRIMER:
        # the alignment covers the terminus: that is the primer
        q = q0 + covered
        errors = distance(oligo.seq[-covered:], seq[q0:q])
        return EndCall(Hit(oligo, q0, q, errors), "terminal", terminus, q, 0)
    far = find(seq, lo, q0 - CLIP_SLACK) if at_read_end else None
    if far is not None:
        return EndCall(far, "not_located", pos, q0, pos - terminus)
    # no primer: beside another alignment of the read (a rearranged
    # read), or where a primer cut short may lie, the end is undetermined
    before = q0 - lo + max(0, covered)
    origin = None
    if not at_read_end or MIN_PRIMER <= before < PRIMER_LEN:
        origin = UNDETERMINED
    return EndCall(None, origin, pos, q0, pos - terminus)
