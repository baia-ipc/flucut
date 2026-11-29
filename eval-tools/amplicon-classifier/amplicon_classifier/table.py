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
    left_position, left_primer, left_primer_errors, left_origin
    right_position, right_primer, right_primer_errors, right_origin
                            the first and the last template base on the
                            reference, the primer before or after it, its
                            errors, terminal or internal
    template_length         bases of the read between the two ends
    deletions               deleted intervals of the reference, inclusive
    category                the class of the amplicon; for a read which
                            does not map, the class of the read
    identity                of the aligned bases to the reference
    template_from, template_to
                            the template in the read as sequenced
    parts                   the amplicons of the read in the order of the
                            read: unit numbers, `x` for an amplicon joined
                            to them which does not map (e.g. `1,x,2`)
"""

import gzip
from dataclasses import dataclass, field
from typing import Iterator

from .primers import OLIGOS

COLUMNS = ("read", "unit", "units", "read_length", "reference", "strand",
           "left_position", "left_primer", "left_primer_errors",
           "left_origin", "right_position", "right_primer",
           "right_primer_errors", "right_origin", "template_length",
           "deletions", "category", "identity", "template_from",
           "template_to", "parts")
HEADER = "\t".join(COLUMNS) + "\n"
# the conserved terminus of each primer (by name): its kind and length
_OLIGOS = {o.name: o for o in OLIGOS}


@dataclass
class TableEnd:
    """An end of an amplicon as the table gives it (0-based position)."""
    pos: int
    primer: str | None
    errors: int | None
    origin: str

    @property
    def kind(self) -> str:
        """12, 13 (the terminus of the primer) or none."""
        return _OLIGOS[self.primer].kind if self.primer else "none"

    @property
    def terminus_len(self) -> int:
        return _OLIGOS[self.primer].terminus_len if self.primer else 0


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

    def end_of_kind(self, kind: str) -> TableEnd | None:
        """The end with a primer of the terminus `kind`, the usual side
        first (12: left, 13: right)."""
        ends = (self.left, self.right) if kind == "12" else \
            (self.right, self.left)
        for end in ends:
            if end.kind == kind:
                return end
        return None


@dataclass
class TableRead:
    """A read: its amplicons in the order of the read (None for one
    joined to them which does not map), or, for a read which does not
    map, its class (`unmapped`)."""
    name: str
    length: int
    units: list[TableUnit] = field(default_factory=list)
    layout: list[TableUnit | None] = field(default_factory=list)
    unmapped: str | None = None

    @property
    def truth(self) -> str:
        """The class of the read: of its one amplicon, `several`, or the
        class of a read which does not map."""
        if self.unmapped:
            return self.unmapped
        return self.units[0].category if len(self.units) == 1 \
            else "several"


def _end(fields: list[str], at: int) -> TableEnd:
    primer = fields[at + 1]
    return TableEnd(int(fields[at]) - 1, None if primer == "." else primer,
                    None if primer == "." else int(fields[at + 2]),
                    fields[at + 3])


def _read(name: str, lines: list[list[str]]) -> TableRead:
    first = lines[0]
    read = TableRead(name, int(first[3]))
    if first[1] == "0":
        read.unmapped = first[16]
        return read
    for f in lines:
        read.units.append(TableUnit(
            f[4], f[5] == "-", _end(f, 6), _end(f, 10), int(f[3]), f[16],
            int(f[18]) - 1, int(f[19])))
    read.layout = [None if k == "x" else read.units[int(k) - 1]
                   for k in first[20].split(",")]
    return read


def read_from_rows(rows: list[str]) -> TableRead:
    """A read from its lines of the table."""
    lines = [row.rstrip("\n").split("\t") for row in rows]
    return _read(lines[0][0], lines)


def read_table(path: str) -> Iterator[TableRead]:
    """The reads of a per-read table, in its order."""
    with gzip.open(path, "rt") as handle:
        header = handle.readline().rstrip("\n").split("\t")
        if tuple(header) != COLUMNS:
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
