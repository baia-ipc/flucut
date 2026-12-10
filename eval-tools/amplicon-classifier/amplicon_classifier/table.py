"""The per-read table (reads.tsv.gz): one line per amplicon of each
read, one line for a read which does not map.

This table is what the other evaluation packages read instead of mapping
the reads again: `read_table()` gives, read by read, the amplicons with
their two ends, in the form the comparisons need.

Columns (positions 1-based; `.` for none):

    read, unit, units       the read; the number of the amplicon in it
                            and the amplicons in it (0: not mapped)
    read_length             bases of the read
    reference, strand       the segment reference, the strand of the read
    left_position, left_primer, left_primer_errors, left_origin,
    left_distance
    right_position, right_primer, right_primer_errors, right_origin,
    right_distance
                            the first and the last template base on the
                            reference, the primer before or after it, its
                            errors, the origin of the primer (terminal,
                            internal) or undetermined (see ends.py), the
                            template bases
                            from the conserved terminus of that side
    template_length         bases of the read between the two ends
    deletions               deleted intervals of the reference, inclusive
    category                flucut's category of the amplicon (terminal_5p,
                            internal_5p, internal_3p, deletion, fragment,
                            undetermined)
                            or of a read which does not map
                            (unplaced_amplicon, unplaced_fragment)
    unmapped                for a read which does not map, what its
                            primers say: dimer, offtarget, one_primer,
                            no_primer
    identity                of the aligned bases to the reference
    template_from, template_to
                            the template in the read as sequenced
    parts                   the amplicons of the read in the order of the
                            read: unit numbers, `x` for an amplicon joined
                            to them which does not map (e.g. `1,x,2`)
    cut_class               what cutting the amplicon at its deletions
                            leaves for an assembler that discards reads
                            shorter than --min-part-length: uncut (no
                            deletion), cut (every part long enough),
                            cut_short_end (a part at an end of the
                            template too short), cut_short_between (a
                            part between two deletions too short); `.`
                            for a read which does not map
"""

import gzip
from dataclasses import dataclass, field
from typing import Iterator

from .flucut_classes import end_call, flucut_primer_tag, present_category
from .primers import OLIGOS

COLUMNS = ("read", "unit", "units", "read_length", "reference", "strand",
           "left_position", "left_primer", "left_primer_errors",
           "left_origin", "left_distance", "right_position", "right_primer",
           "right_primer_errors", "right_origin", "right_distance",
           "template_length", "deletions", "category", "unmapped",
           "identity", "template_from", "template_to", "parts", "cut_class")
COL = {name: i for i, name in enumerate(COLUMNS)}
HEADER = "\t".join(COLUMNS) + "\n"
# the conserved terminus of each primer (by name): its kind and length
_OLIGOS = {o.name: o for o in OLIGOS}


@dataclass
class TableEnd:
    """An end of an amplicon as the table gives it (0-based position)."""
    side: str               # left (5', Uni12 side) or right
    pos: int
    primer: str | None
    errors: int | None
    origin: str | None      # terminal, internal (a primer), undetermined
    distance: int           # template bases from the terminus

    @property
    def kind(self) -> str:
        """12, 13 (the terminus of the primer) or none."""
        return _OLIGOS[self.primer].kind if self.primer else "none"

    @property
    def terminus_len(self) -> int:
        return _OLIGOS[self.primer].terminus_len if self.primer else 0

    @property
    def flucut_primer(self) -> str | None:
        """flucut's tag of the primer of this end (fl, fr, ff; None)."""
        return flucut_primer_tag(self.side, self.kind)

    @property
    def call(self) -> str:
        """terminal, internal, `no primer` or undetermined, in flucut's
        terms (see flucut_classes.end_call())."""
        return end_call(self.side, self.kind, self.origin)


@dataclass
class TableUnit:
    """An amplicon of a mapped read (see amplicons.Unit)."""
    reference: str
    reverse: bool
    left: TableEnd
    right: TableEnd
    read_len: int
    category: str
    template_from: int      # the template in the read as sequenced:
    template_to: int        # [from, to), 0-based

    @property
    def read_span(self) -> tuple[int, int]:
        return self.template_from, self.template_to

    @property
    def ends_in_read_order(self) -> tuple[TableEnd, TableEnd]:
        """The end at the start of the read (as sequenced) and the one
        at its end."""
        return (self.right, self.left) if self.reverse else \
            (self.left, self.right)


@dataclass
class TableRead:
    """A read: its amplicons in the order of the read (None for one
    joined to them which does not map), or, for a read which does not
    map, its category (unplaced_amplicon, unplaced_fragment) and what
    its primers say (`unmapped`: dimer, offtarget, one_primer,
    no_primer)."""
    name: str
    length: int
    units: list[TableUnit] = field(default_factory=list)
    layout: list[TableUnit | None] = field(default_factory=list)
    unmapped: str | None = None
    category: str | None = None

    @property
    def truth(self) -> str:
        """The category of the read: of its one amplicon, `several`, or
        that of a read which does not map."""
        if self.unmapped:
            return self.category
        return self.units[0].category if len(self.units) == 1 \
            else "several"


def _end(fields: list[str], side: str) -> TableEnd:
    primer = fields[COL[side + "_primer"]]
    origin = fields[COL[side + "_origin"]]
    return TableEnd(side, int(fields[COL[side + "_position"]]) - 1,
                    None if primer == "." else primer,
                    None if primer == "." else
                    int(fields[COL[side + "_primer_errors"]]),
                    None if origin == "." else origin,
                    int(fields[COL[side + "_distance"]]))


def _read(name: str, lines: list[list[str]]) -> TableRead:
    first = lines[0]
    read = TableRead(name, int(first[COL["read_length"]]))
    if first[COL["unit"]] == "0":
        read.unmapped = first[COL["unmapped"]]
        read.category = present_category(first[COL["category"]])
        return read
    for f in lines:
        read.units.append(TableUnit(
            f[COL["reference"]], f[COL["strand"]] == "-", _end(f, "left"),
            _end(f, "right"), int(f[COL["read_length"]]),
            present_category(f[COL["category"]]),
            int(f[COL["template_from"]]) - 1,
            int(f[COL["template_to"]])))
    read.layout = [None if k == "x" else read.units[int(k) - 1]
                   for k in first[COL["parts"]].split(",")]
    return read


def read_from_rows(rows: list[str]) -> TableRead:
    """A read from its lines of the table."""
    lines = [row.rstrip("\n").split("\t") for row in rows]
    return _read(lines[0][0], lines)


def read_table(path: str) -> Iterator[TableRead]:
    """The reads of a per-read table, in its order."""
    with gzip.open(path, "rt") as handle:
        header = handle.readline().rstrip("\n").split("\t")
        # the last column, cut_class, is not read here
        if tuple(header) not in (COLUMNS, COLUMNS[:-1]):
            raise ValueError(f"{path}: not a per-read table of "
                             "amplicon-classifier (columns differ)")
        name, lines = None, []
        for line in handle:
            fields = line.rstrip("\n").split("\t")
            if fields[0] != name and lines:
                yield _read(name, lines)
                lines = []
            name = fields[0]
            lines.append(fields)
        if lines:
            yield _read(name, lines)
