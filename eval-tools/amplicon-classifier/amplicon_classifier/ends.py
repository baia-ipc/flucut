"""The call of one end of an amplicon, from its alignment and the read
bases outside it.

The end is seen from outside the read: `seq` is the read oriented so
that the end lies at its start, and the reference is oriented alike.
The alignment gives the place: the first template base and its distance
from the conserved terminus. The primer is searched in the unaligned
bases before the alignment and in the aligned ones (at a terminus, and
at a priming site in part, the primer matches the reference and is
aligned), as long as at most MAX_OUTER_ALIGNED aligned bases lie on its
outer side: a read that runs on through a primer-like stretch does not
end at it.
"""

from dataclasses import dataclass
from typing import Callable

import edlib

from .flucut_classes import TERMINAL_WINDOW, UNDETERMINED, place_of_distance
from .primers import EQUALITIES, PRIMER_LEN, Hit, Oligo, distance, find

# template bases the aligner may leave unaligned next to the primer;
# a primer farther from the alignment has its template not aligned
CLIP_SLACK = 5
# a primer cut short at the end of a read keeps at least this many
# bases (as in the simulated reads): at a terminus they are aligned, and
# elsewhere they cannot be told from other bases, which leaves the end
# undetermined
MIN_PRIMER = 6
# aligned read bases allowed on the outer side of a primer (bases that
# continue the reference beyond it)
MAX_OUTER_ALIGNED = 3
# read bases between a primer and a distant alignment that differ from
# the template beside the terminus at no more than this share of them
# are that template, too divergent for the aligner (see docs/method.md)
FLANK_MAX_DIFF = 0.4
# at the 3' end, the reference where the primer of an internal end would
# lie resembles it: at most this many edits from it, or at least
# SITE_PRIMER_END of the SITE_PRIMER_END_LEN bases beside the template
# matching the primer's 3' end
SITE_MAX_EDITS = 6
SITE_PRIMER_END_LEN = 4
SITE_PRIMER_END = 3
# the place of an end may be off by this many bases either way (read
# errors next to the primer): the site is looked for at each
SITE_SHIFT = 1
# at the 3' end, the read bases beside the primer of an internal end are
# compared with the template beside the terminus (at least the first
# number of bases, at most the second), with at most one mismatch in
# TERMINAL_BASES_PER_MISMATCH; they are that template if they also
# differ from the reference at the place at NOT_THE_PLACE bases or more
TERMINAL_BASES = (4, 12)
TERMINAL_BASES_PER_MISMATCH = 6
NOT_THE_PLACE = 2


@dataclass
class EndCall:
    hit: Hit | None
    origin: str | None       # terminal, internal, undetermined;
    #                          None: no primer
    pos: int                 # first template base, oriented reference
    q: int                   # the same in the oriented read
    distance: int            # from the terminus (oriented)
    flank: int = 0           # reference bases of an unaligned terminal
    #                          flank, from the terminus on


def flank_differences(flank: str, ref_seq: str, terminus: int
                      ) -> tuple[int, int]:
    """The edit distance of `flank` (whole) to the template from the
    terminus on (free end), and the reference bases it spans."""
    target = ref_seq[terminus:terminus + len(flank) + len(flank) // 2 + 5]
    if not flank or not target:
        return len(flank), 0
    found = edlib.align(flank, target, mode="SHW", task="locations")
    return found["editDistance"], found["locations"][0][1] + 1


def primer_like_site(ref_seq: str, pos: int, oligo: Oligo) -> bool:
    """Whether the reference bases where `oligo` would lie, before
    `pos` (give or take SITE_SHIFT), resemble it (see SITE_MAX_EDITS)."""
    n, k = len(oligo.seq), SITE_PRIMER_END_LEN
    for end in range(pos - SITE_SHIFT, pos + SITE_SHIFT + 1):
        site = ref_seq[max(0, end - n):max(0, end)]
        if len(site) < n:
            continue
        edits = edlib.align(oligo.seq, site, mode="NW", task="distance",
                            additionalEqualities=EQUALITIES)["editDistance"]
        same = sum(a == b or (a, b) in EQUALITIES
                   for a, b in zip(oligo.seq[-k:], site[-k:]))
        if edits <= SITE_MAX_EDITS or same >= SITE_PRIMER_END:
            return True
    return False


def differences(read: str, template: str) -> int:
    """Mismatches of two stretches, the bases one lacks included."""
    return sum(a != b for a, b in zip(read, template)) + \
        abs(len(read) - len(template))


def terminal_bases(seq: str, q: int, ref_seq: str, terminus: int) -> int:
    """How many read bases from `q` on are the template beside the
    terminus (the most that fit, see TERMINAL_BASES); 0 if too few."""
    shortest, longest = TERMINAL_BASES
    for k in range(longest, shortest - 1, -1):
        read, template = seq[q:q + k], ref_seq[terminus:terminus + k]
        if len(read) < k or len(template) < k:
            continue
        if differences(read, template) <= k // TERMINAL_BASES_PER_MISMATCH:
            return k
    return 0


def call_end(seq: str, lo: int, q0: int, place: Callable[[int], int],
             ref_seq: str, terminus: int, oligo: Oligo, at_read_end: bool,
             check_site: bool = False) -> EndCall:
    """The call of the end whose alignment begins at `q0` of `seq`;
    `lo`: where the read bases free of other alignments begin (0 at the
    end of the read); `place(q)`: the reference position of read base
    `q`; `ref_seq`: the reference, oriented as `seq`; `terminus`: the
    first template base of the reference, whose
    conserved terminus is that of `oligo`; `check_site`: an internal end
    needs a primer-like reference where its primer lies (the 3' end)."""
    near = find(seq, max(lo, q0 - CLIP_SLACK - PRIMER_LEN),
                q0 + MAX_OUTER_ALIGNED + PRIMER_LEN)
    if near is not None and near.end >= q0 - CLIP_SLACK and \
            near.start - q0 <= MAX_OUTER_ALIGNED:
        # the read bases between the primer and the alignment are
        # template: the template begins that many bases farther out
        q = near.end
        pos = place(q) if q >= q0 else place(q0) - (q0 - q)
        origin = place_of_distance(pos - terminus)
        if check_site and origin == "internal":
            # read bases beside the primer which are the template beside
            # the terminus and not the reference at the place: a
            # deletion read, whose junction lies there
            flank = terminal_bases(seq, q, ref_seq, terminus)
            if flank and differences(seq[q:q + flank],
                                     ref_seq[pos:pos + flank]) >= \
                    NOT_THE_PLACE:
                return EndCall(near, "terminal", terminus, q, 0, flank)
            # else no primer anneals at a template unlike it: the
            # mapping does not say where the end lies
            if not primer_like_site(ref_seq, pos, near.oligo):
                origin = UNDETERMINED
        return EndCall(near, origin, pos, q, pos - terminus)
    pos = place(q0)
    covered = terminus - pos
    if covered >= MIN_PRIMER:
        # the alignment covers the terminus: that is the primer
        q = q0 + covered
        errors = distance(oligo.seq[-covered:], seq[q0:q])
        return EndCall(Hit(oligo, q0, q, errors), "terminal", terminus, q, 0)
    far = find(seq, lo, q0 - CLIP_SLACK) if at_read_end else None
    if far is not None:
        # the bases between the primer and the alignment: the template
        # beside the terminus (a deletion read); else the mapping does
        # not say where the end lies
        flank = seq[far.end:q0]
        diff, span = flank_differences(flank, ref_seq, terminus)
        if diff <= FLANK_MAX_DIFF * len(flank):
            return EndCall(far, "terminal", terminus, far.end, 0, span)
        return EndCall(far, UNDETERMINED, pos, q0, pos - terminus)
    # no primer: beside another alignment of the read (a rearranged
    # read), where a primer cut short may lie, or at the terminus with
    # fewer terminus bases than a primer cut short keeps, the end is
    # undetermined
    before = q0 - lo + max(0, covered)
    origin = None
    if not at_read_end or MIN_PRIMER <= before < PRIMER_LEN or \
            pos - terminus <= TERMINAL_WINDOW:
        origin = UNDETERMINED
    return EndCall(None, origin, pos, q0, pos - terminus)
