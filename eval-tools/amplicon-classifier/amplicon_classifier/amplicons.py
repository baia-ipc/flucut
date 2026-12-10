"""From the alignments of a read to its amplicons.

A read is one amplicon, or several joined end to end, or none (a read
which does not map: a primer dimer, an amplicon of another template).
Each amplicon ("unit") is described by its two ends on the reference
(see ends.py) and by the deletions of its alignment.

Left and right are those of the reference (its plus strand): the left
end of a unit is at the lower coordinate, whatever the orientation in
which the read was sequenced.
"""

from dataclasses import dataclass, field

from .ends import call_end
from .flucut_classes import (MIN_DELETION, category,
                             end_call, flucut_primer_tag)
from .mapping import Alignment
from .primers import N_CONTROLS, Hit, Oligo, contains_primer, find
from .references import Reference
from .seqio import revcomp

# bases by which the overlaps of a split alignment on the reference and in
# the read may differ (indels of the read in the overlap)
SPLIT_SLACK = 10


@dataclass
class Params:
    oligos: tuple[Oligo, ...]
    tail_len: int = 10           # bases before a primer which are reported
    min_aligned: int = 30        # shorter alignments are ignored
    min_deletion: int = MIN_DELETION
    # the parts of a cut read shorter than this are counted: the minimum
    # read length of the assembler (None: not asked)
    min_part: int | None = None


# what cutting an amplicon at its deletions leaves for an assembler that
# discards reads shorter than a minimum length (IRMA: 150): no deletion;
# every part long enough; a part at an end of the template too short; a
# part between two deletions too short
CUT_CLASSES = ("uncut", "cut", "cut_short_end", "cut_short_between")


@dataclass
class End:
    side: str                # left (the 5' end, Uni12 side) or right
    pos: int                 # reference position of the template base
    # left: first template base of the oriented read; right: one past
    # the last
    q: int
    hit: Hit | None
    # terminal, internal (with a primer), undetermined; None: no primer
    origin: str | None
    distance: int = 0        # template bases from the conserved terminus
    control: tuple = ()      # which controls were found here
    before: str = ""         # the bases of the read before the primer
    flank: int = 0           # bases of an unaligned terminal flank

    @property
    def kind(self) -> str:
        return self.hit.oligo.kind if self.hit else "none"

    @property
    def flucut_primer(self) -> str | None:
        """flucut's tag of the primer of this end (fl, fr, ff; None)."""
        return flucut_primer_tag(self.side, self.kind)

    @property
    def call(self) -> str:
        """The call of the end in flucut's terms (see end_call())."""
        return end_call(self.side, self.kind, self.origin)


@dataclass
class Unit:
    ref: Reference
    reverse: bool
    blocks: list[tuple[int, int]]
    left: End
    right: End
    read_len: int
    deletions: list[tuple[int, int]] = field(default_factory=list)
    aligned: int = 0
    errors: int = 0

    @property
    def template_len(self) -> int:
        return self.right.q - self.left.q

    @property
    def read_span(self) -> tuple[int, int]:
        """The template in the read as sequenced: [from, to)."""
        if self.reverse:
            return self.read_len - self.right.q, self.read_len - self.left.q
        return self.left.q, self.right.q

    @property
    def read_extent(self) -> tuple[int, int]:
        """The template with its primers in the read as sequenced."""
        n = self.read_len
        low = self.left.hit.start if self.left.hit else self.left.q
        high = n - self.right.hit.start if self.right.hit else self.right.q
        return (n - high, n - low) if self.reverse else (low, high)

    def short_parts(self, min_part: int | None
                    ) -> list[tuple[int, int, bool]]:
        """The parts of the amplicon cut at its deletions that are shorter
        than `min_part` bases: (from, to, between), the blocks of the
        reference they cover (the length of a part in the read differs
        from it by its insertions and deletions) and whether the part lies
        between two deletions. An amplicon without a deletion is not cut,
        and with no minimum length no part is short."""
        if not self.deletions or min_part is None:
            return []
        last = len(self.blocks) - 1
        return [(start, end, 0 < i < last)
                for i, (start, end) in enumerate(self.blocks)
                if end - start < min_part]

    def cut_class(self, min_part: int | None) -> str:
        """One of CUT_CLASSES; a short part between two deletions
        decides before one at an end."""
        if not self.deletions:
            return "uncut"
        short = self.short_parts(min_part)
        if any(between for _, _, between in short):
            return "cut_short_between"
        return "cut_short_end" if short else "cut"

    @property
    def n_primers(self) -> int:
        return (self.left.hit is not None) + (self.right.hit is not None)

    @property
    def category(self) -> str:
        """flucut's category, by its precedence (see
        flucut_classes.category())."""
        return category(bool(self.deletions), self.left.call,
                        self.right.call)


def _joined(first: Alignment, second: Alignment) -> bool:
    """Whether two alignments, in the order of the oriented read, are
    parts of one template: same reference and strand, in the same order
    in the read and on the reference, no primer in the read between
    them."""
    if first.ref != second.ref or first.reverse != second.reverse:
        return False
    if find(first.seq, first.qe, second.qs) is not None:
        return False
    in_order = second.qs > first.qs and second.qe > first.qe
    if second.rs >= first.re - 30:
        return in_order
    return in_order and second.re > first.re and _split(first, second)


def _split(first: Alignment, second: Alignment) -> bool:
    """Whether two alignments which overlap on the reference by more than
    a few bases are one alignment split by the aligner: they overlap by
    about as much in the read, so the same bases were aligned twice. A
    read which carries a stretch twice (a duplication) has no such
    overlap in the read, and its two alignments stay apart."""
    on_reference = first.re - second.rs
    in_read = first.qe - second.qs
    return in_read > 0 and \
        abs(on_reference - in_read) <= max(SPLIT_SLACK, on_reference // 5)


def _free_from(q0: int, others: list[tuple[int, int]]) -> int:
    """Where the read bases before `q0` that no other alignment covers
    begin (0: the end of the read)."""
    return min(q0, max((e for s, e in others if s < q0), default=0))


def _ends(first: Alignment, last: Alignment, ref: Reference,
          others: list[tuple[int, int]], p: Params) -> tuple[End, End]:
    """The two ends of a unit whose alignments run from `first` to
    `last`; `others`: the intervals of the read (in the orientation of
    the alignments) covered by the alignments of other units."""
    seq, n, size = first.seq, len(first.seq), ref.length
    lo = _free_from(first.qs, others)
    left = call_end(seq, lo, first.qs,
                    lambda q: first.ref_of(min(q, first.qe - 1), True),
                    ref.seq, ref.first_template, p.oligos[0], lo == 0)
    rc = revcomp(seq)
    flipped = [(n - e, n - s) for s, e in others]
    q0 = n - last.qe
    lo = _free_from(q0, flipped)
    right = call_end(rc, lo, q0, lambda q: size - 1 - last.ref_of(
        max(n - 1 - q, last.qs), False), revcomp(ref.seq), ref.t13,
        p.oligos[1], lo == 0, facing=p.oligos[0])
    ends = []
    for side, c, oriented in (("left", left, seq), ("right", right, rc)):
        start = c.hit.start if c.hit else c.q
        window = (max(0, start - PRIMER_WINDOW), start + PRIMER_WINDOW)
        control = tuple(find(oriented, *window, control=i) is not None
                        for i in range(N_CONTROLS))
        before = oriented[max(0, c.hit.start - p.tail_len):c.hit.start] \
            if c.hit else ""
        pos, q = (c.pos, c.q) if side == "left" else \
            (size - 1 - c.pos, n - c.q)
        ends.append(End(side, pos, q, c.hit, c.origin, c.distance, control,
                        before, c.flank))
    return ends[0], ends[1]


# the controls are searched in this many bases on each side of where the
# primer is or would be
PRIMER_WINDOW = 15


def _make_unit(chain: list[Alignment], ref: Reference,
               others: list[tuple[int, int]], p: Params) -> Unit:
    """A unit from alignments in the order of the oriented read."""
    first, last = chain[0], chain[-1]
    left, right = _ends(first, last, ref, others, p)
    unit = Unit(ref, first.reverse, [], left, right, len(first.seq))
    _add_blocks(unit, chain, p.min_deletion)
    unit.errors = max(0, unit.errors)
    _add_flanks(unit, p.min_deletion)
    return unit


def _add_blocks(unit: Unit, chain: list[Alignment], min_deletion: int
                ) -> None:
    """The covered blocks and the deletions of a unit, and its aligned
    bases and errors, from the pieces of its alignments."""
    prev_q = prev_r = None
    for aln in chain:
        for piece in aln.pieces(min_deletion):
            prev_q, prev_r = _add_piece(unit, aln, piece, prev_q, prev_r,
                                        min_deletion)
        unit.aligned += sum(aln.bl)
        unit.errors += aln.mismatches


def _add_piece(unit: Unit, aln: Alignment, piece: tuple[int, int, int, int],
               prev_q: int | None, prev_r: int | None, min_deletion: int
               ) -> tuple[int, int]:
    """Add a piece (qs, qe, rs, re) of `aln` to the blocks of the unit,
    after the piece which ended at `prev_q` of the read and `prev_r` of
    the reference; returns where this one ends. Between two aligned
    pieces, the bases of the reference without a counterpart in the read
    are a deletion; a stretch present in both which did not align is
    template, and counted as covered."""
    qs, qe, rs, re = piece
    if prev_r is not None and qs < prev_q and rs - prev_r >= min_deletion:
        # bases of the read which fit both flanks of a deletion were
        # aligned to both: they are counted once, with the second flank
        start, end = unit.blocks[-1]
        prev_r = max(start, end - (prev_q - qs))
        unit.blocks[-1] = (start, prev_r)
    if prev_r is None:
        unit.blocks.append((rs, re))
    elif (rs - prev_r) - max(0, qs - prev_q) >= min_deletion:
        unit.deletions.append((prev_r, rs))
        unit.blocks.append((rs, re))
        if aln.bq[0] != qs:      # a deletion inside the alignment
            unit.errors -= rs - prev_r
    else:
        unit.blocks[-1] = (unit.blocks[-1][0], max(re, unit.blocks[-1][1]))
    return qe, max(re, prev_r or re)


def _add_flanks(unit: Unit, min_deletion: int) -> None:
    """The unaligned terminal flanks of a unit (see ends.py) as covered
    blocks; the reference they lack before the alignment is a deletion
    when it is at least `min_deletion` bases."""
    ref = unit.ref
    if unit.left.flank:
        flank = (ref.first_template, ref.first_template + unit.left.flank)
        first = unit.blocks[0]
        if first[0] - flank[1] >= min_deletion:
            unit.deletions.insert(0, (flank[1], first[0]))
            unit.blocks.insert(0, flank)
        else:
            unit.blocks[0] = (min(flank[0], first[0]), first[1])
    if unit.right.flank:
        end = ref.last_template + 1
        flank = (end - unit.right.flank, end)
        last = unit.blocks[-1]
        if flank[0] - last[1] >= min_deletion:
            unit.deletions.append((last[1], flank[0]))
            unit.blocks.append(flank)
        else:
            unit.blocks[-1] = (last[0], max(flank[1], last[1]))


def _parts(units: list[Unit], seq: str, p: Params) -> list[Unit | None]:
    """The amplicons of a read in its order: its units, and None for each
    stretch of the read outside them which contains a primer and at least
    `min_aligned` other bases: an amplicon which does not map (not
    influenza) joined to the others. `seq`: the read as sequenced."""
    parts: list[Unit | None] = []
    at = 0
    for unit in sorted(units, key=lambda u: u.read_extent[0]):
        low, high = unit.read_extent
        gap = seq[at:low]
        if len(gap) >= p.min_aligned + 12 and \
                contains_primer(gap, p.oligos):
            parts.append(None)
        parts.append(unit)
        at = max(at, high)
    gap = seq[at:]
    if len(gap) >= p.min_aligned + 12 and contains_primer(gap, p.oligos):
        parts.append(None)
    return parts


def _chains(alns: list[Alignment]) -> list[list[Alignment]]:
    """The alignments of a read (in the order of the read as sequenced)
    grouped into templates, each in the order of its oriented read."""
    chains: list[list[Alignment]] = []
    for aln in alns:
        if chains:
            prev = chains[-1][-1] if not aln.reverse else chains[-1][0]
            if aln.reverse and _joined(aln, prev):
                chains[-1].insert(0, aln)
                continue
            if not aln.reverse and _joined(prev, aln):
                chains[-1].append(aln)
                continue
        chains.append([aln])
    return chains


def _covered(chain: list[Alignment], n: int, reverse: bool
             ) -> list[tuple[int, int]]:
    """The read intervals of the alignments of a chain, in the
    orientation of a unit of strand `reverse`."""
    out = []
    for aln in chain:
        s, e = aln.qs, aln.qe
        if aln.reverse != reverse:
            s, e = n - e, n - s
        out.append((s, e))
    return out


def build_units(alignments: list[Alignment], refs: dict[str, Reference],
                p: Params
                ) -> tuple[list[Unit], list[str], list[Unit | None]]:
    """The units of a read, in the order of the read as sequenced, the
    kind of each junction between consecutive units, and all the
    amplicons of the read (see _parts())."""
    alns = [a for a in alignments if a.qe - a.qs >= p.min_aligned]
    alns.sort(key=lambda a: a.read_start)
    chains = _chains(alns)
    units = []
    for chain in chains:
        n, reverse = len(chain[0].seq), chain[0].reverse
        others = [iv for c in chains if c is not chain
                  for iv in _covered(c, n, reverse)]
        units.append(_make_unit(chain, refs[chain[0].ref], others, p))
    junctions = []
    for a, b in zip(units, units[1:]):
        facing = (a.left if a.reverse else a.right,
                  b.right if b.reverse else b.left)
        if facing[0].hit or facing[1].hit:
            junctions.append("amplicons joined end to end")
        elif a.ref is b.ref:
            junctions.append("same segment, rearranged")
        else:
            junctions.append("different segments, no primer")
    parts: list[Unit | None] = []
    if units:
        first = alns[0]
        seq = revcomp(first.seq) if first.reverse else first.seq
        parts = _parts(units, seq, p)
    return units, junctions, parts
