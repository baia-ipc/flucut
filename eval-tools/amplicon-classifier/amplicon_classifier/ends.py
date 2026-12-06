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
from .primers import (EQUALITIES, MAX_ERRORS, PRIMER_LEN, READ_END, Hit,
                      Oligo, distance, find)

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
# at the 3' end, Uni13 whole at a terminus (all PRIMER_LEN read bases
# present) may have this many edits; a primer cut short, inside the
# segment, and Uni12, MAX_ERRORS
TERMINAL_MAX_ERRORS = 3
# at the 3' end, the reference where the primer of an internal end lies
# matches the primer's 3' end: at least SITE_PRIMER_END of the
# SITE_PRIMER_END_LEN bases next to the template
SITE_PRIMER_END_LEN = 4
SITE_PRIMER_END = 3
# the place of an end may be off by this many bases either way (read
# errors next to the primer): the reference is compared at each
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


def primer_end_site(ref_seq: str, pos: int, oligo: Oligo) -> bool:
    """Whether the reference bases next to the template before `pos`
    (give or take SITE_SHIFT) match the 3' end of `oligo` (see
    SITE_PRIMER_END)."""
    k = SITE_PRIMER_END_LEN
    for end in range(pos - SITE_SHIFT, pos + SITE_SHIFT + 1):
        site = ref_seq[max(0, end - k):max(0, end)]
        same = sum(a == b or (a, b) in EQUALITIES
                   for a, b in zip(oligo.seq[-k:], site))
        if len(site) == k and same >= SITE_PRIMER_END:
            return True
    return False


def primer_or_genome(stretch: str, ref_seq: str, pos: int, oligo: Oligo
                     ) -> int:
    """Whether the read's primer stretch is closer (in edits) to `oligo`
    (1) or to the reference which continues the template beyond `pos`,
    give or take SITE_SHIFT (-1); 0 for a tie. The stretch is compared
    whole with the primer, and with the reference from the place on
    (a prefix of it)."""
    to_primer = edlib.align(stretch, oligo.seq, mode="NW", task="distance",
                            additionalEqualities=EQUALITIES)["editDistance"]
    to_genome = len(stretch)
    back = stretch[::-1]
    for end in range(pos - SITE_SHIFT, pos + SITE_SHIFT + 1):
        genome = ref_seq[max(0, end - 2 * len(stretch)):max(0, end)][::-1]
        if genome:
            to_genome = min(to_genome, edlib.align(
                back, genome, mode="SHW", task="distance")["editDistance"])
    return (to_primer < to_genome) - (to_primer > to_genome)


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


def _placed(hit: Hit | None, q0: int, place: Callable[[int], int]
            ) -> tuple[Hit, int] | None:
    """A primer next to the alignment beginning at `q0`, with the first
    template base it gives the end (the read bases between them are
    template); None if it lies too far out, or has more than
    MAX_OUTER_ALIGNED aligned bases on its outer side."""
    if hit is None or hit.end < q0 - CLIP_SLACK or \
            hit.start - q0 > MAX_OUTER_ALIGNED:
        return None
    q = hit.end
    return hit, (place(q) if q >= q0 else place(q0) - (q0 - q))


def _whole_primer(seq: str, first: int, last: int, oligo: Oligo
                  ) -> Hit | None:
    """`oligo` with at most TERMINAL_MAX_ERRORS edits in seq[first:last],
    counted only where the read holds the whole primer: at least
    PRIMER_LEN read bases of the window end where the match ends, so no
    outer bases of the primer are missing (a primer cut short at the end
    of the read is not matched with more than MAX_ERRORS edits)."""
    hit = find(seq, first, last, (oligo,), max_errors=TERMINAL_MAX_ERRORS)
    if hit is None or hit.end - PRIMER_LEN < first:
        return None
    return hit


def _near_primer(seq: str, first: int, last: int, q0: int,
                 place: Callable[[int], int], terminus: int, oligo: Oligo,
                 facing: Oligo | None, late: bool = False
                 ) -> tuple[Hit, int] | None:
    """The primer next to the alignment and the place it gives the end.
    At the 5' end the best of the primers; at the 3' end (`facing`:
    Uni12 there) Uni13 (`oligo`), or with `late` (where neither it nor
    the aligned terminus is the primer) Uni13 whole with up to
    TERMINAL_MAX_ERRORS edits at the terminus, else Uni12 inside the
    segment."""
    if facing is None:
        return _placed(find(seq, first, last), q0, place)
    if not late:
        return _placed(find(seq, first, last, (oligo,)), q0, place)
    found = _placed(_whole_primer(seq, first, last, oligo), q0, place)
    if found and found[1] - terminus <= TERMINAL_WINDOW:
        return found
    found = _placed(find(seq, first, last, (facing,)), q0, place)
    if found and found[1] - terminus > TERMINAL_WINDOW:
        return found
    return None


def _internal_three_prime(seq: str, near: Hit, pos: int, ref_seq: str,
                          terminus: int, q0: int, place: Callable[[int], int],
                          lo: int, at_read_end: bool) -> EndCall:
    """The call of a 3' end whose primer `near` lies inside the segment,
    at `pos` (see docs/method.md, classes 2 to 5)."""
    q = near.end
    if near.oligo.kind == "13":
        # read bases beside Uni13 which are the template beside the
        # terminus and not the reference at the place: a deletion read,
        # whose junction lies there
        flank = terminal_bases(seq, q, ref_seq, terminus)
        if flank and differences(seq[q:q + flank],
                                 ref_seq[pos:pos + flank]) >= NOT_THE_PLACE:
            return EndCall(near, "terminal", terminus, q, 0, flank)
    closer = primer_or_genome(seq[near.start:near.end], ref_seq, pos,
                              near.oligo)
    if closer < 0:
        # a read which ends at genome reading like the primer: an end
        # without a primer, judged as any other (see _without_primer)
        start = place(q0)
        origin = _without_primer(q0 - lo, start - terminus, at_read_end)
        return EndCall(None, origin, start, q0, start - terminus)
    if closer == 0 or not primer_end_site(ref_seq, pos, near.oligo):
        # a primer as close to the genome as to the primer, or at a
        # reference unlike its 3' end: the mapping cannot tell
        return EndCall(near, UNDETERMINED, pos, q, pos - terminus)
    return EndCall(near, "internal", pos, q, pos - terminus)


def _covered_terminus(seq: str, q0: int, covered: int, terminus: int,
                      oligo: Oligo) -> EndCall:
    """The call of an end whose alignment covers `covered` bases of the
    conserved terminus: they are the primer, whole or cut short."""
    q = q0 + covered
    errors = distance(oligo.seq[-covered:], seq[q0:q])
    return EndCall(Hit(oligo, q0, q, errors), "terminal", terminus, q, 0)


def _far_primer(seq: str, lo: int, q0: int, oligo: Oligo,
                facing: Oligo | None) -> Hit | None:
    """A primer in the last READ_END bases of the read, in those free of
    other alignments and farther from the alignment than CLIP_SLACK (at
    the 3' end Uni13, else Uni12)."""
    hi = min(q0 - CLIP_SLACK, READ_END + PRIMER_LEN)
    if facing is None:
        return find(seq, lo, hi)
    return find(seq, lo, hi, (oligo,)) or find(seq, lo, hi, (facing,))


def _terminal_flank(far: Hit, flank: str, ref_seq: str, terminus: int,
                    primer_of_terminus: bool) -> EndCall | None:
    """The call of an end whose primer `far` lies beyond the alignment,
    with the read bases `flank` between them: terminal if they are the
    template beside the terminus (with at most FLANK_MAX_DIFF of their
    bases different) and the primer may be that of a terminus; else
    None."""
    diff, span = flank_differences(flank, ref_seq, terminus)
    if primer_of_terminus and diff <= FLANK_MAX_DIFF * len(flank):
        return EndCall(far, "terminal", terminus, far.end, 0, span)
    return None


def _without_primer(before: int, distance_in: int, at_read_end: bool
                    ) -> str | None:
    """UNDETERMINED where a primer may lie without being found: beside
    another alignment of the read, with `before` read bases before the
    alignment where a primer cut short may lie, or `distance_in` bases
    from the terminus within the terminal window; else None."""
    if not at_read_end or MIN_PRIMER <= before < PRIMER_LEN or \
            distance_in <= TERMINAL_WINDOW:
        return UNDETERMINED
    return None


def call_end(seq: str, lo: int, q0: int, place: Callable[[int], int],
             ref_seq: str, terminus: int, oligo: Oligo, at_read_end: bool,
             facing: Oligo | None = None) -> EndCall:
    """The call of the end whose alignment begins at `q0` of `seq`;
    `lo`: where the read bases free of other alignments begin (0 at the
    end of the read); `place(q)`: the reference position of read base
    `q`; `ref_seq`: the reference, oriented as `seq`; `terminus`: the
    first template base of the reference, whose
    conserved terminus is that of `oligo`; `facing`: at the 3' end, the
    other primer (Uni12), searched only where `oligo` is not found."""
    three_prime = facing is not None
    window = (max(lo, q0 - CLIP_SLACK - PRIMER_LEN),
              q0 + MAX_OUTER_ALIGNED + PRIMER_LEN)
    near = _near_primer(seq, *window, q0, place, terminus, oligo, facing)
    pos = place(q0)
    covered = terminus - pos
    if near is None and covered >= MIN_PRIMER:
        return _covered_terminus(seq, q0, covered, terminus, oligo)
    if near is None and three_prime:
        near = _near_primer(seq, *window, q0, place, terminus, oligo,
                            facing, late=True)
    if near is not None:
        hit, at = near
        origin = place_of_distance(at - terminus)
        if three_prime and origin == "internal":
            return _internal_three_prime(seq, hit, at, ref_seq, terminus,
                                         q0, place, lo, at_read_end)
        return EndCall(hit, origin, at, hit.end, at - terminus)
    far = _far_primer(seq, lo, q0, oligo, facing) if at_read_end else None
    if far is not None:
        # the bases between the primer and the alignment: the template
        # beside the terminus (a deletion read; at the 3' end only after
        # Uni13, Uni12 being no primer of a terminus there); else the
        # mapping does not say where the end lies
        call = _terminal_flank(far, seq[far.end:q0], ref_seq, terminus,
                               not three_prime or far.oligo == oligo)
        return call or EndCall(far, UNDETERMINED, pos, q0, pos - terminus)
    # no primer: beside another alignment of the read (a rearranged
    # read), where a primer cut short may lie, or at the terminus with
    # fewer terminus bases than a primer cut short keeps, the end is
    # undetermined
    origin = _without_primer(q0 - lo + max(0, covered), pos - terminus,
                             at_read_end)
    return EndCall(None, origin, pos, q0, pos - terminus)
