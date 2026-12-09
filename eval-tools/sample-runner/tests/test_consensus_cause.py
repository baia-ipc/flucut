"""The cause of a changed position: internal priming needs a base on both
sides, never a gap."""

from sample_runner.consensus_rows import cause, has_gap


def primed_row(**given) -> dict:
    """A position at an internal priming site where the untrimmed call
    holds the primer's base and the trimmed call does not."""
    row = {"internal_site": "HA:1087", "reads_start": 300, "reads_end": 0,
           "call_start": "A", "call_end": "", "before": "A", "after": "G",
           "before_is_primer": "yes", "after_is_primer": "no",
           "codon_before": "AAA", "codon_after": "AGA",
           "near_long_gap": "no", "segment_long_gap": "no"}
    return row | given


def test_a_substitution_to_the_template_is_internal_priming():
    assert cause(primed_row()) == "internal priming"


def test_a_base_against_a_gap_is_not_internal_priming():
    row = primed_row(after="-", codon_after="A-A")
    assert has_gap(row)
    assert cause(row) == ""


def test_a_gap_in_the_untrimmed_call_is_not_internal_priming():
    assert cause(primed_row(before="-", codon_before="---")) == ""


def test_a_codon_with_a_gap_is_not_internal_priming():
    row = primed_row(codon_before="---", codon_after="TCT")
    assert has_gap(row)
    assert cause(row) == ""


def test_a_missing_codon_is_not_a_gap():
    assert not has_gap(primed_row(codon_before=None, codon_after=""))


def test_long_indel_limit_decides_long_gap():
    from sample_runner import consensus_pairs as cp
    a = "ACGT" * 10 + "A" * 12 + "TGCA" * 10
    b = "ACGT" * 10 + "TGCA" * 10
    kinds = {d["kind"] for d in cp.compare_segment(a, a, b, b)}
    assert "long_indel" in kinds              # 12 columns, limit 10
    kinds = {d["kind"] for d in cp.compare_segment(a, a, b, b, 1000)}
    assert kinds == {"indel"}
