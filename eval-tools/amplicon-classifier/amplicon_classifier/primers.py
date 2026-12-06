"""The universal primers and their search in a read.

What is searched is the part of a primer which every scheme shares: the
conserved terminus of the segments (12 bases for Uni12, 13 for Uni13).
The tail which a scheme adds before it differs between laboratories, so
it is not assumed: the bases found before the terminus are reported
instead (see analysis.py).

A primer is a match of the whole terminus with at most MAX_ERRORS edits
(a mismatch, an inserted or a missing base, outer bases cut off the
read included). Each search is repeated with controls: the bases of the
primer in another order, at least 5 edits from the primers, their usual
tails and their reverse complements. Their hits measure how often a
primer is found by chance; a control can resemble an adapter of a
library, so three are used and the middle rate is reported.
"""

from dataclasses import dataclass

import edlib

from .seqio import revcomp

# edits allowed in a primer: on the simulated reads, 2 finds as many
# true primers as 3 with fewer chance matches (see docs/method.md)
MAX_ERRORS = 2

# degenerate bases of the primers, and N
EQUALITIES = [("R", "A"), ("R", "G"), ("Y", "C"), ("Y", "T"), ("N", "A"),
               ("N", "C"), ("N", "G"), ("N", "T"), ("N", "R")]


@dataclass(frozen=True)
class Oligo:
    """The conserved terminus of a primer, 5' to 3'; `kind` is the end of
    the segment it binds ("12": the start of the plus strand, "13": its
    end)."""
    name: str
    seq: str
    kind: str
    controls: tuple[str, ...]

    @property
    def terminus_len(self) -> int:
        return len(self.seq)


# Uni12 with its degenerate fourth base (A or G), and Uni13, each with
# its controls
N_CONTROLS = 3
OLIGOS = (Oligo("Uni12", "AGCRAAAGCAGG", "12",
                ("RGGAAAGGAACC", "RGACACGGGAAA", "RCAAGGACGGAA")),
          Oligo("Uni13", "AGTAGAAACAAGG", "13",
                ("TAACAAGGGAAGA", "GGCAAAGAAATGA", "GGAAATACGGAAA")))

# the primer of a read end is searched in this many bases of the end
# of the read (adapters and barcodes come before it), whether the end
# is aligned or not
READ_END = 100
PRIMER_LEN = max(len(o.seq) for o in OLIGOS)


@dataclass(frozen=True)
class Hit:
    """A primer found in a read: its bases are seq[start:end]."""
    oligo: Oligo
    start: int
    end: int
    errors: int


def distance(query: str, target: str) -> int:
    """The edit distance of `query` to its best match in `target`."""
    if not target:
        return len(query)
    return edlib.align(query, target, mode="HW", task="distance",
                       additionalEqualities=EQUALITIES)["editDistance"]


def find(seq: str, first: int, last: int, oligos: tuple[Oligo, ...] =
         OLIGOS, control: int | None = None, max_errors: int = MAX_ERRORS
         ) -> Hit | None:
    """The best primer in seq[first:last] with at most `max_errors`
    edits: the fewest errors, and of equal ones the one ending last.
    With `control`, the controls of that number are searched
    instead."""
    best: Hit | None = None
    target = seq[max(0, first):max(0, last)]
    for oligo in oligos:
        query = oligo.seq if control is None else oligo.controls[control]
        if len(target) < len(query) - max_errors:
            continue
        found = edlib.align(query, target, mode="HW", task="locations",
                            k=max_errors, additionalEqualities=EQUALITIES)
        errors = found["editDistance"]
        if errors < 0:
            continue
        start, end = max(found["locations"], key=lambda loc: loc[1])
        hit = Hit(oligo, first + start, first + end + 1, errors)
        if best is None or (errors, -hit.end) < (best.errors, -best.end):
            best = hit
    return best


def contains_primer(seq: str, oligos: tuple[Oligo, ...] = OLIGOS) -> bool:
    """Whether a primer, on either strand, lies anywhere in `seq`."""
    return any(find(s, 0, len(s), oligos) is not None
               for s in (seq, revcomp(seq)))
