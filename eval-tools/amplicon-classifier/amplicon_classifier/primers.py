"""The universal primers and their search in a read.

What is searched is the part of a primer which every scheme shares: the
conserved terminus of the segments (12 bases for Uni12, 13 for Uni13).
The tail which a scheme adds before it differs between laboratories, so
it is not assumed: the bases found before the terminus are reported
instead (see analysis.py), and show which tail, barcode or adapter the
reads really carry.

A primer is searched next to the boundary of an alignment of the read:
the mapping says where the template of the read begins, so the primer
must end there. This is what makes the search more specific than one in
a window at the read end: a primer-like sequence elsewhere in the read is
not taken for the primer which started the amplicon.

Each search is repeated with controls: the bases of the primer in
another order, sequences of the same composition which no amplicon
should contain (each at least 5 edits from the primers, their usual
tails and their reverse complements). The hits of a control measure how
often a primer is found by chance. A control can still resemble an
adapter or a barcode of a library, and then be found in most reads:
three are used for each primer, and the middle one of their rates is
reported.
"""

from dataclasses import dataclass

import edlib

from .flucut_rules import (FlucutRules, edge_errors, max_errors,
                           truncated_forms)
from .seqio import revcomp

# degenerate bases of the primers, and N
_EQUALITIES = [("R", "A"), ("R", "G"), ("Y", "C"), ("Y", "T"), ("N", "A"),
               ("N", "C"), ("N", "G"), ("N", "T"), ("N", "R")]

# with fewer bases of the read between two alignments, a primer found
# there is template which resembles it (see amplicons._joined())
MIN_PRIMER_BASES = 8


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
# its control
N_CONTROLS = 3
OLIGOS = (Oligo("Uni12", "AGCRAAAGCAGG", "12",
                ("RGGAAAGGAACC", "RGACACGGGAAA", "RCAAGGACGGAA")),
          Oligo("Uni13", "AGTAGAAACAAGG", "13",
                ("TAACAAGGGAAGA", "GGCAAAGAAATGA", "GGAAATACGGAAA")))


@dataclass(frozen=True)
class Hit:
    """A primer found in a read: its bases are seq[start:end]; `missing`
    outer (5') bases of it are absent (cut short at an end of the read,
    or, with `overhang`, beyond the edge of the read)."""
    oligo: Oligo
    start: int
    end: int
    errors: int
    missing: int
    overhang: bool = False


def _end_hits(seq: str, first: int, last: int, query: str,
              rules: FlucutRules, at_read_end: bool, at_edge: bool,
              oligo: Oligo) -> list[Hit]:
    """The hits of `query` (a primer or a control, of `oligo`) in
    seq[first:last]: whole, or, at an end of the read, cut short; one
    overhanging the edge of the read (`at_edge`: `first` is 0) only if
    none is found otherwise, as flucut does."""
    size = len(query)
    target = seq[first:last]
    forms = truncated_forms(rules, size) if at_read_end else \
        [(0, max_errors(rules, size))]
    hits: list[Hit] = []
    for t, k_t in forms:
        if len(target) < size - t:
            continue
        found = edlib.align(query[t:], target, mode="HW", task="locations",
                            k=k_t, additionalEqualities=_EQUALITIES)
        if found["editDistance"] < 0:
            continue
        for start, end in found["locations"]:
            hits.append(Hit(oligo, first + start, first + end + 1,
                            found["editDistance"], t))
    if hits or not at_edge:
        return hits
    for q, allowed in sorted(edge_errors(rules, size).items()):
        rest = query[q:]
        found = edlib.align(rest, target[:len(rest) + allowed], mode="SHW",
                            task="locations", k=allowed,
                            additionalEqualities=_EQUALITIES)
        if found["editDistance"] < 0:
            continue
        end = found["locations"][0][1]
        hits.append(Hit(oligo, 0, end + 1, found["editDistance"], q, True))
    return hits


def search_left(seq: str, boundary: int, oligos: tuple[Oligo, ...],
                max_gap: int, rules: FlucutRules,
                control: int | None = None) -> Hit | None:
    """Find a primer ending near `boundary`, the index of `seq` at which
    an alignment of the read begins.

    The primer may end up to `max_gap` bases before the boundary (template
    bases which the aligner clipped) or lie inside the alignment (primer
    bases which match the reference). Within `read_end_window` bases of
    the start of `seq` it may be cut short (see flucut_rules). With
    `control`, the controls of that number are searched instead of the
    primers.
    """
    best: Hit | None = None
    best_score: tuple[float, int] | None = None
    for oligo in oligos:
        query = oligo.seq if control is None else oligo.controls[control]
        size = len(query)
        first = max(0, boundary - size - max_gap)
        last = min(len(seq), boundary + size + 3)
        hits = _end_hits(seq, first, last, query, rules,
                         first <= rules.read_end_window, first == 0, oligo)
        for hit in hits:
            if boundary - hit.end > max_gap:
                continue
            score = (hit.errors / (size - hit.missing),
                     abs(hit.end - boundary))
            if best_score is None or score < best_score:
                best_score, best = score, hit
    return best


def search_read_start(seq: str, oligos: tuple[Oligo, ...],
                      rules: FlucutRules, control: int | None = None
                      ) -> Hit | None:
    """Find a primer within `window` bases of the start of a read which
    has no alignment (so no boundary to search at): the best match, and
    among equal ones the first."""
    best: Hit | None = None
    best_score: tuple[float, int] | None = None
    for oligo in oligos:
        query = oligo.seq if control is None else oligo.controls[control]
        size = len(query)
        for hit in _end_hits(seq, 0, rules.read_end_window + size, query,
                             rules, True, True, oligo):
            score = (hit.errors / (size - hit.missing), hit.start)
            if best_score is None or score < best_score:
                best_score, best = score, hit
    return best


def contains_primer(seq: str, oligos: tuple[Oligo, ...],
                    max_errors: int = 1) -> bool:
    """Whether a primer, on either strand, lies anywhere in `seq`, with at
    most `max_errors` errors (strict: the whole sequence is searched)."""
    for oligo in oligos:
        for query in (oligo.seq, revcomp(oligo.seq)):
            if edlib.align(query, seq, mode="HW", task="distance",
                           k=max_errors,
                           additionalEqualities=_EQUALITIES
                           )["editDistance"] >= 0:
                return True
    return False


def search_before(seq: str, boundary: int, oligos: tuple[Oligo, ...],
                  min_gap: int, max_gap: int, rules: FlucutRules
                  ) -> Hit | None:
    """Find a whole primer which ends between `min_gap` and `max_gap`
    bases before `boundary`; of several, the one nearest to it."""
    best: Hit | None = None
    first = max(0, boundary - max_gap - max(len(o.seq) for o in oligos))
    target = seq[first:max(first, boundary - min_gap)]
    for oligo in oligos:
        if len(target) < len(oligo.seq):
            continue
        result = edlib.align(oligo.seq, target, mode="HW", task="locations",
                             k=max_errors(rules, len(oligo.seq)),
                             additionalEqualities=_EQUALITIES)
        if result["editDistance"] < 0:
            continue
        start, end = max(result["locations"], key=lambda loc: loc[1])
        hit = Hit(oligo, first + start, first + end + 1,
                  result["editDistance"], 0)
        if boundary - hit.end <= max_gap and (
                best is None or hit.end > best.end):
            best = hit
    return best
