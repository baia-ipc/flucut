"""The comparison of two consensus sequences."""

import random

from irma_before_after.arms import compare_arms, compatible


def seq(n, seed=1):
    rng = random.Random(seed)
    return "".join(rng.choice("ACGT") for _ in range(n))


def test_identical_and_compatible_bases_are_no_difference():
    a = seq(200)
    b = a[:50] + "N" + a[51:80] + "R" + a[81:]
    # R is A or G: compatible if the base of a is one of them
    b = b[:80] + ("A" if a[80] in "AG" else "C") + b[81:]
    ends, diffs = compare_arms(a, b)
    assert all(v == 0 for v in ends.values())
    assert [d for d in diffs if d[3] != "substitution"] == []
    assert compatible("N", "T") and compatible("R", "G")
    assert not compatible("R", "C")


def test_a_substitution_is_found_at_its_position():
    a = seq(300)
    other = "A" if a[99] != "A" else "C"
    b = a[:99] + other + a[100:]
    ends, diffs = compare_arms(a, b)
    assert diffs == [(100, a[99], other, "substitution")]


def test_a_long_deletion_is_one_gap_not_scattered_bases():
    a = seq(600, 2)
    b = a[:200] + a[260:]
    ends, diffs = compare_arms(a, b)
    assert [d[3] for d in diffs] == ["deletion"] * 60
    # the gap may slide over repeated bases, but it is one run of 60
    start = diffs[0][0]
    assert [d[0] for d in diffs] == list(range(start, start + 60))
    assert 195 <= start <= 205


def test_ends_are_counted_apart():
    a = seq(300, 3)
    b = a[10:290]
    ends, diffs = compare_arms(a, b)
    assert diffs == []
    assert ends["start_only_first"] == 10 and ends["end_only_first"] == 10
    ends, diffs = compare_arms(a, b, ends_as_differences=True)
    assert len(diffs) == 20 and {d[3] for d in diffs} == {"deletion"}
