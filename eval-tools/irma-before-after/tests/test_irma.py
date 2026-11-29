"""Reading an IRMA run: names, subtype, amended consensus, and the checks
of a consensus against its reference."""

from irma_before_after.irma import (_deletions, _primers_inside, gene_of,
                                    irma_subtype, read_amended)
from testing import UNI12, random_seq


def test_irma_names_and_consensus_checks():
    assert gene_of("A_HA_H5") == "HA" and gene_of("A_MP") == "M"
    assert _deletions([(0, 200, 30, 230), (200, 440, 2100, 2340)]) == \
        [[231, 2100]]
    assert _deletions([(0, 200, 30, 230), (350, 500, 380, 530)]) == []
    joined = random_seq(200, 40) + "CCTTGTTTCTACT" + random_seq(30, 41) \
        + UNI12 + random_seq(200, 42)
    assert _primers_inside(joined) == 2
    assert _primers_inside(random_seq(400, 43)) == 0


def test_subtype_of_irma():
    assert irma_subtype([["4-A_HA_H5", 400], ["4-A_NA_N1", 250],
                         ["4-A_HA_H3", 20], ["5-A_NA_N8", 900]]) == "H5N1"
    assert irma_subtype([["4-A_HA_H5", 400]]) == "H5N?"
    assert irma_subtype([["1-initial", 1000]]) is None


def test_amended_consensus_numbered_by_segment(tmp_path):
    folder = tmp_path / "amended_consensus"
    folder.mkdir()
    # segments 2 and 7 only: the number is the segment, not an order
    (folder / "s_IRMA_2.fa").write_text(">s_2\nACGT\n")
    (folder / "s_IRMA_7.fa").write_text(">s_7\nGGCC\n")
    assert read_amended(str(tmp_path)) == {"PB1": "ACGT", "M": "GGCC"}
