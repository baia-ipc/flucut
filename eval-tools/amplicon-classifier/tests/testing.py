"""Helpers of the tests, shared with the tests of the comparison
packages (their conftest.py puts this directory on the path)."""

import random

import amplicon_classifier.analysis as analysis
from amplicon_classifier.amplicons import Params, build_units
from amplicon_classifier.mapping import Alignment
from amplicon_classifier.primers import OLIGOS
from amplicon_classifier.references import Reference
from amplicon_classifier.seqio import revcomp
from amplicon_classifier.table import TableRead, read_from_rows

UNI12 = "AGCAAAAGCAGG"
UNI13_RC = "CCTTGTTTCTACT"


def random_seq(n: int, seed: int) -> str:
    rng = random.Random(seed)
    return "".join(rng.choice("ACGT") for _ in range(n))


def make_params() -> Params:
    return Params(OLIGOS)


def make_reference() -> Reference:
    """A segment of 600 bases with its conserved termini."""
    seq = UNI12 + random_seq(600 - 25, 1) + UNI13_RC
    return Reference("ref", "test segment 4", seq, 4, 12, 13)


def exact_alignment(ref: Reference, read: str, qs: int, rs: int, n: int,
                    reverse: bool = False) -> Alignment:
    """The alignment of read[qs:qs+n] to ref[rs:rs+n], without errors;
    for a reverse alignment `read` is given as it aligns (the reverse
    complement of the read sequenced)."""
    assert read[qs:qs + n] == ref.seq[rs:rs + n]
    return Alignment(ref.name, reverse, rs, rs + n, qs, qs + n, read, 0,
                     [qs], [rs], [n])


def classified_read(name: str, alignments: list[Alignment],
                    references: dict[str, Reference], params: Params
                    ) -> TableRead:
    """A read classified from its alignments, as the per-read table gives
    it back."""
    units, _, layout = build_units(alignments, references, params)
    analysis._state.update(params=params,
                           index={n: i for i, n in enumerate(references)})
    result = analysis.BatchResult()
    parts = analysis._layout(units, layout)
    for k, unit in enumerate(units, 1):
        analysis._count_unit(result, name, k, len(units), unit, parts)
    return read_from_rows(result.rows)


__all__ = ["UNI12", "UNI13_RC", "random_seq", "exact_alignment", "revcomp",
           "make_params", "make_reference", "classified_read"]
