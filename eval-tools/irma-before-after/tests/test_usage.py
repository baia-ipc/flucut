"""Which reads an IRMA run assembled, by their class."""

import gzip

from amplicon_classifier.table import HEADER
from irma_before_after.irma import IrmaRun
from irma_before_after.usage import count_usage

ROW = ("{name}\t1\t1\t300\tr\t+\t13\tUni12\t0\tterminal\t0\t288\t.\t.\t"
       "internal\t0\t276\t.\t{category}\t.\t0.99\t13\t288\t1\n")
UNMAPPED = "{name}\t0\t0\t50\t.\t.\t.\t.\t.\t.\t.\t.\t.\t.\t.\t.\t30\t.\t" \
    "unplaced_fragment\tdimer\t.\t.\t.\t.\n"


def test_reads_assembled_by_class(tmp_path):
    path = tmp_path / "reads.tsv.gz"
    with gzip.open(path, "wt") as handle:
        handle.write(HEADER + ROW.format(name="a", category="terminal_5p")
                     + ROW.format(name="b", category="deletion")
                     + UNMAPPED.format(name="c"))
    run = IrmaRun("after", "x", used={"a": "HA", "b": "NA"})
    counts = count_usage(str(path), {"r": "HA"}, [run])
    assert counts["irma", "after", "terminal_5p", True] == 1
    assert counts["irma", "after", "deletion", True] == 1
    assert counts["irma", "after", "unplaced_fragment", False] == 1
    assert counts["irma_segment", "after", True] == 1
    assert counts["irma_segment", "after", False] == 1


def test_the_stored_spelling_of_the_5p_terminal_category(tmp_path):
    path = tmp_path / "reads.tsv.gz"
    with gzip.open(path, "wt") as handle:
        handle.write(HEADER + ROW.format(name="a", category="full"))
    run = IrmaRun("after", "x", used={"a": "HA"})
    counts = count_usage(str(path), {"r": "HA"}, [run])
    assert counts["irma", "after", "terminal_5p", True] == 1
