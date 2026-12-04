"""The primer search: a whole primer within the error allowance."""

from amplicon_classifier.primers import (MAX_ERRORS, OLIGOS, contains_primer,
                                         find)

UNI12 = "AGCAAAAGCAGG"


def test_finds_the_whole_primer():
    read = "TTTTTTTTTT" + UNI12 + "ACGTACGTAC"
    hit = find(read, 0, len(read))
    assert (hit.oligo.name, hit.start, hit.end, hit.errors) == \
        ("Uni12", 10, 22, 0)


def test_allows_the_errors_and_no_more():
    two = "AGCAAATGCTGG"
    assert find(two, 0, len(two)).errors == MAX_ERRORS
    three = "TGCAAATGCTGG"
    assert find(three, 0, len(three)) is None


def test_a_primer_cut_short_beyond_the_allowance_is_not_found():
    read = UNI12[4:] + "ACGTACGTACGTAC"
    assert find(read, 0, len(read)) is None


def test_searches_only_the_window():
    read = UNI12 + "A" * 30
    assert find(read, 5, len(read)) is None


def test_controls_are_searched_apart():
    read = "TT" + OLIGOS[0].controls[0].replace("R", "A") + "TT"
    assert find(read, 0, len(read)) is None
    assert find(read, 0, len(read), control=0) is not None


def test_contains_primer_on_either_strand():
    assert contains_primer("ACGT" * 5 + "CCTGCTTTTGCT" + "ACGT" * 5)
    assert not contains_primer("ACGT" * 10)
