"""The reader of an IRMA output directory."""

import os

from irma_before_after.irma_output import GENES, IrmaRun


def make_run(path, segments):
    """An IRMA output with the consensus of the segments given, each of
    a different length (the segment number times 10, in bases)."""
    os.makedirs(path / "amended_consensus")
    for n in segments:
        seq = "ACGT" * (n * 3) + "AC"
        (path / ("A_%s_H1.fasta" % GENES[n] if n == 4
                 else "A_%s.fasta" % GENES[n])).write_text(
            ">r\n%s\n" % seq)
        (path / "amended_consensus" / ("run_%d.fa" % n)).write_text(
            ">run_%d\n%sN\n" % (n, seq))


def test_amended_consensus_is_numbered_by_segment(tmp_path):
    """An incomplete run has files only for the segments assembled, and
    the number in the name is the segment number."""
    make_run(tmp_path, [2, 4, 5, 7])
    run = IrmaRun(str(tmp_path))
    found = run.amended_segments()
    assert sorted(found) == [2, 4, 5, 7]
    for n, seq in found.items():
        assert len(seq) == n * 12 + 3
        assert seq[:-1] == run.plain(n)
        assert run.amended(n) == seq
    assert run.amended(1) is None and run.plain(1) is None
    assert run.segment_name(4) == "A_HA_H1"
