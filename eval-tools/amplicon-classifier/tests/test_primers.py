import edlib

from testing import UNI12, random_seq
from amplicon_classifier.flucut_rules import (DEFAULT_RULES, edge_errors,
                                             truncated_forms)
from amplicon_classifier.primers import (OLIGOS, contains_primer, search_left,
                                         search_read_start)
from amplicon_classifier.seqio import revcomp

RULES = DEFAULT_RULES


def test_primer_at_the_boundary():
    read = random_seq(40, 2) + UNI12 + random_seq(100, 3)
    hit = search_left(read, 52, OLIGOS, 10, RULES)
    assert (hit.oligo.name, hit.start, hit.end, hit.errors) == \
        ("Uni12", 40, 52, 0)


def test_primer_inside_the_alignment():
    # the aligner aligned the primer bases too: the boundary is before it
    read = random_seq(40, 2) + UNI12 + random_seq(100, 3)
    hit = search_left(read, 40, OLIGOS, 10, RULES)
    assert (hit.start, hit.end) == (40, 52)


def test_primer_with_errors_and_degenerate_base():
    primer = "AGCGAAAGCTGG"          # G variant, one substitution
    read = random_seq(30, 4) + primer + random_seq(100, 5)
    hit = search_left(read, 42, OLIGOS, 10, RULES)
    assert hit.oligo.name == "Uni12" and hit.errors == 1


def test_primer_far_from_the_boundary_is_not_taken():
    read = UNI12 + random_seq(200, 6)
    assert search_left(read, 150, OLIGOS, 10, RULES) is None


def test_read_beginning_inside_the_primer():
    read = UNI12[3:] + random_seq(100, 7)
    hit = search_left(read, 9, OLIGOS, 10, RULES)
    assert hit.end == 9 and hit.missing == 3


def test_primer_overhanging_the_edge_of_a_read():
    keep = RULES.min_edge_bases - 2
    read = UNI12[-keep:] + random_seq(100, 13)
    hit = search_left(read, keep, OLIGOS, 10, RULES)
    assert hit.overhang and (hit.start, hit.end) == (0, keep)


def test_primer_cut_short_after_a_flank():
    # the outer bases missing, the read going on before them (an adapter)
    read = random_seq(20, 14) + UNI12[3:] + random_seq(100, 15)
    hit = search_left(read, 29, OLIGOS, 10, RULES)
    assert (hit.end, hit.errors) == (29, 0) and hit.missing in (2, 3)


def test_flucuts_costs_of_missing_bases():
    # the shortest form left is half of the primer, at least 8 bases;
    # the forms cut short are allowed one error less
    assert truncated_forms(RULES, 12) == [(0, 2), (1, 1), (2, 1), (3, 0),
                                         (4, 0)]
    # at the edge, up to half of what is left can overhang the read
    edge = edge_errors(RULES, 12)
    assert min(12 - q for q in edge) == 4
    assert edge[1] == 1


def test_no_primer_in_a_random_read():
    read = random_seq(300, 8)
    assert search_left(read, 60, OLIGOS, 10, RULES) is None


def test_primer_at_the_start_of_a_read_not_mapped():
    read = random_seq(25, 9) + "AGTAGAAACAAGG" + random_seq(80, 10)
    hit = search_read_start(read, OLIGOS, RULES)
    assert hit.oligo.name == "Uni13" and hit.end == 38


def test_contains_primer_on_either_strand():
    assert contains_primer(random_seq(50, 11) + revcomp(UNI12), OLIGOS)
    assert not contains_primer(random_seq(200, 12), OLIGOS)


def test_controls_are_far_from_the_primers():
    real = ["AGCAAAAGCAGG", "AGCGAAAGCAGG", "AGTAGAAACAAGG",
            "ACGCGTGATCAGTAGAAACAAGG", "CGGGTTATTAGTAGAAACAAGG"]
    real += [revcomp(s) for s in real]
    for oligo in OLIGOS:
        assert len(set(oligo.controls)) == len(oligo.controls)
        for control in oligo.controls:
            assert sorted(control) == sorted(oligo.seq)
            for seq in real:
                distance = edlib.align(
                    control, seq, mode="HW",
                    additionalEqualities=[("R", "A"), ("R", "G")]
                )["editDistance"]
                assert distance >= 5
