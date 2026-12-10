"""The per-read table: what is written is what the comparison packages
read back."""

import gzip

import amplicon_classifier.analysis as analysis
from amplicon_classifier.amplicons import build_units
from amplicon_classifier.analysis import BatchResult, _count_unit, _layout
from amplicon_classifier.table import HEADER, read_table
from testing import UNI12, exact_alignment


def _write(tmp_path, rows: list[str]) -> str:
    path = tmp_path / "reads.tsv.gz"
    with gzip.open(path, "wt") as handle:
        handle.write(HEADER + "".join(rows))
    return str(path)


def test_a_read_and_its_amplicon(tmp_path, reference, params):
    template = reference.seq[100:400]
    read = "TTGT" + UNI12 + template + "GG"
    aln = exact_alignment(reference, read, 16, 100, 300)
    units, _, layout = build_units([aln], {reference.name: reference},
                                   params)
    analysis._state.update(params=params, index={reference.name: 0})
    result = BatchResult()
    _count_unit(result, "r1", 1, 1, units[0], _layout(units, layout))
    unmapped = ("r2\t0\t0\t50" + "\t." * 12 + "\t30\t.\tunplaced_fragment"
                "\tdimer\t.\t.\t.\t.\n")
    reads = list(read_table(_write(tmp_path, result.rows + [unmapped])))
    assert [r.name for r in reads] == ["r1", "r2"]
    unit = reads[0].units[0]
    assert unit.left.primer == "Uni12" and unit.left.kind == "12"
    assert unit.left.pos == units[0].left.pos
    assert unit.left.terminus_len == 12 and unit.right.kind == "none"
    assert unit.read_span == units[0].read_span == (16, 316)
    assert reads[0].layout == [unit] and reads[0].truth == unit.category
    assert reads[1].unmapped == "dimer"
    assert reads[1].truth == "unplaced_fragment"


def test_a_joined_amplicon_which_does_not_map(tmp_path):
    row = ("r\t{k}\t2\t900\tref\t+\t13\tUni12\t0\tterminal\t0\t400\t.\t."
           "\t.\t186\t388\t.\tfull\t.\t0.99\t{a}\t{b}\t1,x,2\n")
    path = _write(tmp_path, [row.format(k=1, a=13, b=400),
                             row.format(k=2, a=500, b=887)])
    read = next(read_table(path))
    assert len(read.units) == 2 and read.layout[1] is None
    assert read.layout[2] is read.units[1] and read.truth == "several"


def test_ends_in_the_order_of_the_read(tmp_path):
    row = ("r\t1\t1\t900\tref\t-\t13\tUni12\t0\tterminal\t0\t400\tUni13"
           "\t1\tinternal\t186\t388\t.\tinternal_3p\t.\t0.99\t20\t408"
           "\t1\n")
    unit = next(read_table(_write(tmp_path, [row]))).units[0]
    start, end = unit.ends_in_read_order
    assert (start.side, start.call, start.flucut_primer) == \
        ("right", "internal", "fr")
    assert (end.side, end.call, end.flucut_primer) == \
        ("left", "terminal", "fl")


def test_the_stored_spelling_of_a_category_is_read_by_its_present_name(
        tmp_path):
    """Tables written with the category `full` give `terminal_5p`."""
    row = ("r\t1\t1\t900\tref\t+\t13\tUni12\t0\tterminal\t0\t400\t."
           "\t.\t.\t186\t388\t.\t{category}\t.\t0.99\t13\t400\t1\n")
    for category in ("full", "terminal_5p"):
        read = next(read_table(_write(tmp_path,
                                      [row.format(category=category)])))
        assert read.units[0].category == "terminal_5p"
        assert read.truth == "terminal_5p"
    unmapped = ("u\t0\t0\t120\t.\t.\t.\t.\t.\t.\t.\t.\t.\t.\t.\t.\t."
                "\t.\tfull\tdimer\t.\t.\t.\t.\t.\n")
    assert next(read_table(_write(tmp_path, [unmapped]))).truth \
        == "terminal_5p"


def test_the_stored_spelling_in_a_summary_is_present_in_both():
    from amplicon_classifier.flucut_classes import present_summary
    summary = {"amplicons": {"categories": {"full": 5, "deletion": 2}}}
    present_summary(summary)
    assert summary["amplicons"]["categories"] == {"terminal_5p": 5,
                                                  "deletion": 2}
    present_summary(summary)
    assert summary["amplicons"]["categories"]["terminal_5p"] == 5
