"""The limits of the rules of ends.py: each constant is tested just
inside and just outside its boundary."""

from dataclasses import replace

import pytest

from testing import (UNI12, UNI13_RC, block_alignment, exact_alignment,
                     random_seq, revcomp)
from amplicon_classifier.amplicons import build_units
from amplicon_classifier.ends import primer_end_site, terminal_bases
from amplicon_classifier.primers import OLIGOS

FLANK = random_seq(30, 20)


def units_of(reference, params, alignments):
    return build_units(alignments, {reference.name: reference}, params)[0]


def other_bases(seq: str) -> str:
    """Bases which differ from those of `seq` at every position."""
    return "".join("ACGT"[("ACGT".index(b) + 1) % 4] for b in seq)


def substitute(seq: str, count: int) -> str:
    """`seq` with `count` bases changed, evenly spread."""
    bases = list(seq)
    for i in range(count):
        at = i * len(seq) // count
        bases[at] = other_bases(bases[at])
    return "".join(bases)


def test_flank_the_aligner_leaves_differs_at_most_by_the_limit(reference,
                                                               params):
    # 20 bases beside the primer, then the alignment: the flank is the
    # template beside the terminus with at most 40% of its bases
    # different (8 of 20)
    length = 20
    for differences, origin in ((8, "terminal"), (9, "undetermined")):
        flank = substitute(reference.seq[12:12 + length], differences)
        read = FLANK + reference.seq[:12] + flank + reference.seq[400:] + \
            FLANK
        aln = exact_alignment(reference, read, 42 + length, 400, 200)
        (unit,) = units_of(reference, params, [aln])
        assert unit.left.origin == origin


def test_terminal_bases_counts_the_template_beside_the_terminus():
    ref_seq = random_seq(60, 31)
    terminus = 13
    # read bases which are the template beside the terminus, then bases
    # which differ from it: the template bases counted are the first k
    # (from 4, at most 12)
    for k, counted in ((3, 0), (4, 4), (12, 12), (13, 12)):
        template = ref_seq[terminus:terminus + k]
        rest = other_bases(ref_seq[terminus + k:terminus + 40])
        assert terminal_bases(template + rest, 0, ref_seq, terminus) == \
            counted


@pytest.mark.parametrize("k, flank", [(3, 0), (4, 4)])
def test_3_prime_junction_with_k_template_bases(reference, params, k,
                                                flank):
    # k template bases beside the terminus between the alignment and the
    # primer (at most 5: farther out the flank is aligned on its own): a
    # deletion read when at least 4 of them are there
    read = FLANK + reference.seq[:300] + reference.seq[587 - k:587] + \
        UNI13_RC + FLANK
    aln = exact_alignment(reference, read, 30, 0, 300)
    (unit,) = units_of(reference, params, [aln])
    assert unit.right.flank == flank
    assert (unit.right.origin == "terminal") == (flank > 0)


def test_3_prime_site_differs_from_the_read_at_not_the_place(reference,
                                                              params):
    # the reference before a site reads like the template beside the
    # terminus, with `d` bases changed; the read carries the template
    # beside the terminus there (`d` mismatches of its alignment): it is
    # the junction of a deletion read when the reference differs from
    # it at 2 bases or more, else a real site
    template = reference.seq[575:587]
    site = "CCTGGGTTTTGCT"
    for d, origin in ((1, "internal"), (2, "terminal")):
        ref = replace(reference, seq=reference.seq[:288] +
                      substitute(template, d) + site +
                      reference.seq[301:])
        read = FLANK + ref.seq[:288] + template + UNI13_RC + FLANK
        aln = block_alignment(ref, read, [(30, 0, 300)], mismatches=d)
        (unit,) = units_of(ref, params, [aln])
        assert unit.right.origin == origin


def end_site_reference(shift: int, pos: int = 20) -> str:
    """A reference of C with the last 4 bases of Uni13 so that they end
    `shift` bases after `pos`."""
    tail = OLIGOS[1].seq[-4:]
    seq = "C" * 40
    return seq[:pos + shift - 4] + tail + seq[pos + shift:]


def test_primer_end_site_may_lie_one_base_off():
    oligo = OLIGOS[1]
    for shift in range(-3, 4):
        found = primer_end_site(end_site_reference(shift), 20, oligo)
        assert found == (abs(shift) <= 1)


def three_prime_end(unit):
    right = unit.right
    return right.call, right.pos, right.distance, right.flank


def test_3_prime_calls_are_the_same_on_the_minus_strand(reference, params):
    # a read sequenced on the minus strand is aligned in the orientation
    # of the reference: the ends are those of the reference either way
    site = reference.seq[300:313]
    ref = replace(reference, seq=reference.seq[:300] + site +
                  reference.seq[313:])
    cases = [
        (ref, FLANK + ref.seq[:300] + UNI13_RC + FLANK, 300),
        (reference, FLANK + reference.seq[:300] + reference.seq[582:] +
         revcomp(FLANK), 300),
        (reference, FLANK + reference.seq + revcomp(FLANK), 600)]
    for ref, read, n in cases:
        qs = 30
        calls = [three_prime_end(units_of(ref, params, [
            exact_alignment(ref, read, qs, 0, n, reverse=reverse)])[0])
            for reverse in (False, True)]
        assert calls[0] == calls[1]
        assert calls[0][0] != "no primer"


def test_internal_3_prime_end_with_an_insertion_near_it(reference, params):
    # a base inserted in the last 5 aligned bases, and a mismatch in
    # the last 3: the place of the end and its call do not change
    site = "CCTGGGTTTTGCT"
    ref = replace(reference, seq=reference.seq[:300] + site +
                  reference.seq[313:])
    inserted = FLANK + ref.seq[:295] + "T" + ref.seq[295:300] + UNI13_RC
    aln = block_alignment(ref, inserted + FLANK,
                          [(30, 0, 295), (326, 295, 5)], mismatches=1)
    (unit,) = units_of(ref, params, [aln])
    assert (unit.right.call, unit.right.pos) == ("internal", 299)
    changed = ref.seq[:297] + other_bases(ref.seq[297]) + ref.seq[298:300]
    read = FLANK + changed + UNI13_RC + FLANK
    aln = block_alignment(ref, read, [(30, 0, 300)], mismatches=1)
    (unit,) = units_of(ref, params, [aln])
    assert (unit.right.call, unit.right.pos) == ("internal", 299)


def test_internal_5_prime_end_with_an_insertion_near_it(reference, params):
    # a base inserted in the first 5 aligned bases, and a mismatch in
    # the first 3: the place of the end does not change
    tail = reference.seq[300:]
    inserted = FLANK + UNI12 + tail[:3] + "T" + tail[3:] + FLANK
    aln = block_alignment(reference, inserted,
                          [(42, 300, 3), (46, 303, 297)], mismatches=1)
    (unit,) = units_of(reference, params, [aln])
    assert (unit.left.call, unit.left.pos) == ("internal", 300)
    changed = other_bases(tail[1]) + tail[2:]
    read = FLANK + UNI12 + tail[0] + changed + FLANK
    aln = block_alignment(reference, read, [(42, 300, 300)], mismatches=1)
    (unit,) = units_of(reference, params, [aln])
    assert (unit.left.call, unit.left.pos) == ("internal", 300)


def test_uni12_internal_at_the_3_prime_end_needs_a_primer_like_site(
        reference, params):
    # Uni12 beside an alignment which ends inside the segment: internal
    # where the genome beyond matches the primer's 3' end, else the end
    # is undetermined (the mapping cannot tell the primer from genome)
    primer = revcomp(UNI12)
    for site, call in ((primer[:4], "internal"),
                       (reference.seq[300:304], "undetermined")):
        ref = replace(reference, seq=reference.seq[:300] + site +
                      reference.seq[304:])
        read = FLANK + ref.seq[:300] + primer + FLANK
        aln = exact_alignment(ref, read, 30, 0, 300)
        (unit,) = units_of(ref, params, [aln])
        assert unit.right.kind == "12"
        assert unit.right.call == call
        assert unit.category == ("internal_3p" if call == "internal"
                                 else "undetermined")
