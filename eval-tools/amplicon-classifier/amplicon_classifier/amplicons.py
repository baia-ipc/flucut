"""From the alignments of a read to its amplicons.

A read is one amplicon, or several joined end to end, or none (a read
which does not map: a primer dimer, an amplicon of another template).
Each amplicon ("unit") is described by its two ends on the reference:
where its template begins and ends, whether a primer precedes it, and
whether that is at a terminus of the segment or inside it.

Left and right are those of the reference (its plus strand): the left
end of a unit is at the lower coordinate, whatever the orientation in
which the read was sequenced.
"""

from dataclasses import dataclass, field

from .end_checks import (facing_runs_on, primer_is_genome,
                         primer_not_located, short_overhang)
from .flucut_rules import (DEFAULT_RULES, FlucutRules, end_call,
                           flucut_primer_tag, origin_of_distance)
from .mapping import Alignment
from .primers import (MIN_PRIMER_BASES, N_CONTROLS, Hit, Oligo,
                      contains_primer, search_left)
from .references import Reference
from .seqio import revcomp
from .short_flanks import short_flank

# bases by which the overlaps of a split alignment on the reference and in
# the read may differ (indels of the read in the overlap)
SPLIT_SLACK = 10

# the categories of an amplicon: those of flucut (its tag `ct`), in its
# order of precedence (see Unit.category; the last two are reads without
# an alignment, see unmapped.py)
CATEGORIES = ["full", "internal_5p", "internal_3p", "deletion", "fragment",
              "unplaced_amplicon", "unplaced_fragment"]
# the origins of an end with a primer
ORIGINS = ("terminal", "internal", "not_located")


@dataclass
class Params:
    oligos: tuple[Oligo, ...]
    rules: FlucutRules = DEFAULT_RULES   # those mirrored from flucut
    gap: int = 10                # clipped template between primer and
    edge_gap: int = 40           # alignment; at an incomplete reference end
    tail_len: int = 10           # bases before a primer which are reported
    max_flank: int = 64          # bases of a flank too short to map
    # (flucut: twice the probe length)
    min_aligned: int = 30        # shorter alignments are ignored
    min_deletion: int = 80       # as flucut (JUNCTION_MIN_DELETION)


@dataclass
class End:
    side: str                # left (the 5' end, Uni12 side) or right
    pos: int                 # reference position of the template base
    # left: first template base of the oriented read; right: one past
    # the last
    q: int
    hit: Hit | None
    # with a primer: terminal, internal or not_located (see ORIGINS);
    # without: None
    origin: str | None
    # template bases from the conserved terminus of the segment
    distance: int = 0
    control: tuple = ()      # which controls were found here
    before: str = ""         # the bases of the read before the primer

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

    @property
    def n_primers(self) -> int:
        return (self.left.hit is not None) + (self.right.hit is not None)

    @property
    def category(self) -> str:
        """flucut's category, by its precedence: an internal deletion;
        else internally primed at the 5' end; else at the 3' end; else
        full if the 5' end has its primer at the terminus, a fragment
        otherwise."""
        if self.deletions:
            return "deletion"
        if self.left.call == "internal":
            return "internal_5p"
        if self.right.call == "internal":
            return "internal_3p"
        return "full" if self.left.call == "terminal" else "fragment"


def _allowed_gap(distance: int, terminus: int, p: Params) -> int:
    """The bases of template allowed between a primer and the alignment
    of the read, for an alignment which begins `distance` bases inside
    the segment. Far from the terminus only a few (`gap`: bases which
    the aligner clipped). Near it, the sample can differ so much from
    the reference that the alignment begins some bases inside: the
    primer may then be anywhere out to the terminus; and a reference
    without its terminus (`terminus` 0) may lack more bases of the
    segment end, which the read has beyond the reference."""
    if distance > p.edge_gap:
        return p.gap
    return max(0, distance) + (p.gap if terminus else p.edge_gap)


def _internal(distance: int, p: Params) -> bool:
    return origin_of_distance(p.rules, distance) == "internal"


def _searched(aln: Alignment, ref: Reference, p: Params
              ) -> tuple:
    """The primers at the left and right boundaries of an alignment (the
    right one in the coordinates of the reverse complement), whether the
    control was found at each, and the bases before each primer."""
    seq, n = aln.seq, len(aln.seq)
    lgap = _allowed_gap(aln.rs - ref.first_template, ref.t12, p)
    rgap = _allowed_gap(ref.last_template - (aln.re - 1), ref.t13, p)
    rc = revcomp(seq)
    left = search_left(seq, aln.qs, p.oligos, lgap, p.rules)
    right = search_left(rc, n - aln.qe, p.oligos, rgap, p.rules)
    # a primer at an internal end, or none: a flank too short to map may
    # lie between the primer and the alignment, the bases of the segment
    # end beyond a deletion (see short_flanks.py); else the primer may be
    # genome (see end_checks.py)
    lflank = rflank = None
    if left is None or _internal(aln.rs - ref.first_template, p):
        lflank = short_flank(seq, aln.qs, ref.seq, ref.first_template,
                             aln.rs, p, left)
    if lflank is None and left is not None:
        site = aln.ref_of(min(left.end, aln.qe - 1), True)
        if _internal(site - ref.t12, p) and \
                primer_is_genome(seq, left, ref.seq, site, p.rules):
            left = None
    if right is None or _internal(ref.last_template - (aln.re - 1), p):
        rflank = short_flank(rc, n - aln.qe, revcomp(ref.seq), ref.t13,
                             ref.length - aln.re, p, right)
    if rflank is None and right is not None:
        site = ref.length - 1 - aln.ref_of(max(n - right.end, aln.qs + 1)
                                           - 1, False)
        if _internal(site - ref.t13, p) and (
                primer_is_genome(rc, right, revcomp(ref.seq), site,
                                 p.rules) or facing_runs_on(right, p.rules)):
            right = None
    left = None if lflank else left
    right = None if rflank else right
    lctl = tuple(search_left(seq, aln.qs, p.oligos, lgap, p.rules, i)
                 is not None for i in range(N_CONTROLS))
    rctl = tuple(search_left(rc, n - aln.qe, p.oligos, rgap, p.rules, i)
                 is not None for i in range(N_CONTROLS))
    ltail = seq[max(0, left.start - p.tail_len):left.start] if left else ""
    rtail = rc[max(0, right.start - p.tail_len):right.start] if right \
        else ""
    return left, right, lctl, rctl, ltail, rtail, lflank, rflank


def _joined(first: Alignment, second: Alignment, first_right: Hit | None,
            second_left: Hit | None) -> bool:
    """Whether two alignments, in the order of the oriented read, are
    parts of one template: same reference and strand, in the same order
    in the read and on the reference, no primer between them. What lies
    between them is a deletion, or a stretch too different from the
    reference to align (see _make_unit()). The two can overlap in the
    read (bases at a junction which fit both flanks). A primer between
    them needs room: with fewer than MIN_PRIMER_BASES bases of the read
    between the alignments, a primer found there is template which
    resembles it."""
    if first.ref != second.ref or first.reverse != second.reverse:
        return False
    if second.qs - first.qe >= MIN_PRIMER_BASES and (
            first_right is not None or second_left is not None):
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


def _end(side: str, pos: int, q: int, hit: Hit | None, ref: Reference,
         p: Params, control: tuple = (), before: str = "") -> End:
    """An end at reference position `pos`: its distance from the
    terminus of its side, and with a primer its origin by flucut's
    terminal window. A primer overhanging the read with only a few bases
    inside it is kept only at a terminal end (see end_checks.py)."""
    distance = pos - ref.first_template if side == "left" else \
        ref.last_template - pos
    origin = origin_of_distance(p.rules, distance) if hit else None
    if origin != "terminal" and short_overhang(hit, p.rules):
        hit = origin = None
    return End(side, pos, q, hit, origin, distance, control, before)


def _make_unit(chain: list, ref: Reference, p: Params) -> Unit:
    """A unit from alignments in the order of the oriented read, each
    with its searched primers."""
    first, last = chain[0][0], chain[-1][0]
    n = len(first.seq)
    lhit, lctl = chain[0][1], chain[0][3]
    rhit, rctl = chain[-1][2], chain[-1][4]
    if lhit is not None:
        q = min(lhit.end, first.qe - 1)
        left_pos = first.ref_of(q, True)
    else:
        q, left_pos = first.qs, first.rs
    left = _end("left", left_pos, q, lhit, ref, p, lctl, chain[0][5])
    if rhit is not None:
        q = max(n - rhit.end, last.qs + 1)
        right_pos = last.ref_of(q - 1, False)
    else:
        q, right_pos = last.qe, last.re - 1
    right = _end("right", right_pos, q, rhit, ref, p, rctl, chain[-1][6])
    unit = Unit(ref, first.reverse, [], left, right, n)
    # flanks too short to map (see short_flanks.py): the end of the unit
    # is then at the terminus, with the primer found there
    lflank, rflank = chain[0][7], chain[-1][8]
    if lhit is None and lflank is not None:
        hit, start, end = lflank
        unit.left = _end("left", start, hit.end, hit, ref, p, lctl)
        unit.blocks.append((start, end))
        unit.deletions.append((end, first.rs))
    if rhit is None and rflank is not None:
        hit, start, end = rflank          # on the minus strand
        unit.right = _end("right", ref.length - 1 - start, n - hit.end,
                          hit, ref, p, rctl)
    # between two aligned pieces, the bases of the reference without a
    # counterpart in the read are a deletion; a stretch present in both
    # which did not align is template, and counted as covered
    prev_q = prev_r = None
    for aln, *_ in chain:
        for qs, qe, rs, re in aln.pieces(p.min_deletion):
            if prev_r is not None and qs < prev_q and \
                    rs - prev_r >= p.min_deletion:
                # bases of the read which fit both flanks of a deletion
                # were aligned to both: they are counted once, with the
                # second flank (as flucut does at a junction)
                start, end = unit.blocks[-1]
                prev_r = max(start, end - (prev_q - qs))
                unit.blocks[-1] = (start, prev_r)
            if prev_r is None:
                unit.blocks.append((rs, re))
            elif (rs - prev_r) - max(0, qs - prev_q) >= p.min_deletion:
                unit.deletions.append((prev_r, rs))
                unit.blocks.append((rs, re))
                if aln.bq[0] != qs:      # a deletion inside the alignment
                    unit.errors -= rs - prev_r
            else:
                unit.blocks[-1] = (unit.blocks[-1][0],
                                   max(re, unit.blocks[-1][1]))
            prev_q, prev_r = qe, max(re, prev_r or re)
        unit.aligned += sum(aln.bl)
        unit.errors += aln.mismatches
    if rhit is None and rflank is not None:
        _, start, end = rflank
        unit.deletions.append((last.re, ref.length - end))
        unit.blocks.append((ref.length - end, ref.length - start))
    unit.errors = max(0, unit.errors)
    return unit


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


def build_units(alignments: list[Alignment], refs: dict[str, Reference],
                p: Params
                ) -> tuple[list[Unit], list[str], list[Unit | None]]:
    """The units of a read, in the order of the read as sequenced, the
    kind of each junction between consecutive units, and all the
    amplicons of the read (see _parts())."""
    alns = [a for a in alignments if a.qe - a.qs >= p.min_aligned]
    alns.sort(key=lambda a: a.read_start)
    searched = [(a, *_searched(a, refs[a.ref], p)) for a in alns]
    chains: list[list] = []
    for item in searched:
        if chains:
            prev = chains[-1][-1] if not item[0].reverse else chains[-1][0]
            if item[0].reverse:
                ok = _joined(item[0], prev[0], item[2], prev[1])
            else:
                ok = _joined(prev[0], item[0], prev[2], item[1])
            if ok:
                if item[0].reverse:
                    chains[-1].insert(0, item)
                else:
                    chains[-1].append(item)
                continue
        chains.append([item])
    units = [_make_unit(c, refs[c[0][0].ref], p) for c in chains]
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
        _outer_primers(units, seq, p)
        parts = _parts(units, seq, p)
    return units, junctions, parts


def _outer_primers(units: list[Unit], seq: str, p: Params) -> None:
    """The primers at the two ends of the read (`seq`, as sequenced)
    whose template is not aligned next to them (see end_checks.py): the
    end facing that end of the read gets the primer, not located."""
    n = len(seq)
    outer = [(units[0], "right" if units[0].reverse else "left"),
             (units[-1], "left" if units[-1].reverse else "right")]
    for unit, side in outer:
        end = unit.left if side == "left" else unit.right
        if end.hit is not None:
            continue
        oriented = revcomp(seq) if unit.reverse else seq
        if side == "right":
            oriented, boundary = revcomp(oriented), n - end.q
        else:
            boundary = end.q
        hit = primer_not_located(oriented, boundary, p.oligos, p.rules,
                                 p.gap)
        if hit is not None:
            end.hit, end.origin = hit, "not_located"
