"""The consensus of one run against another."""

from irma_before_after.consensus import compare
from testing import random_seq


def test_identical_consensus():
    seq = random_seq(300, 1)
    c = compare(seq, seq)
    assert c["substitutions"] == c["inserted_bases"] == c["deleted_bases"] \
        == 0 and c["length_first"] == 300


def test_kinds_of_differences():
    seq = random_seq(300, 2)
    other = list(seq)
    other[10] = "ACGT"[("ACGT".index(seq[10]) + 1) % 4]   # substitution
    other[50] = "N"                                        # N appeared
    code = {"A": "R", "G": "R", "C": "Y", "T": "Y"}
    other[100] = code[seq[100]]                            # code appeared
    second = "".join(other[:200]) + "".join(other[230:])  # 30 deleted
    c = compare(seq, second)
    assert c["substitutions"] == 1 and c["n_appeared"] == 1
    assert c["code_appeared"] == 1
    assert c["deletions"] == 1 and c["deleted_bases"] == 30
    back = compare(second, seq)
    assert back["n_removed"] == 1 and back["code_removed"] == 1
    assert back["insertions"] == 1 and back["inserted_bases"] == 30
