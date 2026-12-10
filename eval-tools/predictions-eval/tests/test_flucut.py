import json
from collections import Counter
from dataclasses import replace

import numpy as np
import pytest

from predictions_eval.agreement import origin_scores
from predictions_eval.compare import compare_read
from predictions_eval.flucut_summary import (load_group, on_references,
                                             read_coverage)
from predictions_eval.flucut_tags import (load_flucut_reads, parse_part,
                                          predicted_spans,
                                          read_categories)
from predictions_eval.summary import merge
from predictions_example import example_predictions
from report_example import example_summary
from testing import (UNI12, classified_read, exact_alignment, random_seq,
                     revcomp)

LENGTHS = {"ref": 600}


def test_tags_of_a_part():
    part = parse_part("575\tfs:Z:+\tfl:Z:uni12r\tol:Z:terminal"
                      "\tml:Z:ref:13:+\ttl:i:30\ttr:i:23")
    assert part["len"] == 575 and part["ml"] == ("ref", 12, False)
    assert part["tl"] == 30 and part["ol"] == "terminal"


def test_position_on_another_reference():
    lift = {"other": ("ref", np.arange(100) + 12)}
    part = parse_part("100\tfl:Z:uni12r\tml:Z:other:1:+", lift)
    assert part["ml"] == ("ref", 12, False)


def test_predicted_span_of_a_terminal_read():
    part = parse_part("575\tfs:Z:+\tfl:Z:u\tol:Z:terminal\tml:Z:ref:13:+")
    assert predicted_spans(part, LENGTHS) == ("terminal+", "ref",
                                              [(12, 587)])


def test_predicted_span_of_a_deletion():
    part = parse_part("300\tfs:Z:-\tfl:Z:u\tol:Z:terminal\tml:Z:ref:1:+"
                      "\tfr:Z:v\tor:Z:terminal\tmr:Z:ref:600:-")
    assert predicted_spans(part, LENGTHS) == (
        "deletion", "ref", [(0, 150), (450, 600)])


def test_read_without_located_end():
    part = parse_part("300\tfs:Z:+\tfl:Z:u\tol:Z:unknown")
    assert predicted_spans(part, LENGTHS)[0] == "not_located"


def test_category_tag_is_used_when_present():
    # no end located: the category is known only from the tag
    part = parse_part("300\tfs:Z:-\tfl:Z:u\tol:Z:unknown\tct:Z:internal_5p")
    assert predicted_spans(part, LENGTHS) == ("internal_5p-", None, [])
    for unplaced in ("unplaced_amplicon", "unplaced_fragment"):
        part = parse_part(f"300\tfs:Z:.\tct:Z:{unplaced}")
        assert predicted_spans(part, LENGTHS) == ("not_located", None, [])
    # internally primed at the 3' end: a band of its own
    part = parse_part("575\tfs:Z:-\tfl:Z:u\tol:Z:terminal\tml:Z:ref:13:+"
                      "\tfr:Z:v\tor:Z:internal\tmr:Z:ref:400:-"
                      "\tct:Z:internal_3p")
    assert predicted_spans(part, LENGTHS)[0] == "internal_3p-"
    # an end located: the span from its position, the category from the tag
    part = parse_part("575\tfs:Z:+\tfl:Z:u\tol:Z:terminal\tml:Z:ref:13:+"
                      "\tct:Z:terminal_5p")
    assert predicted_spans(part, LENGTHS) == ("terminal+", "ref",
                                              [(12, 587)])
    part = parse_part("300\tfs:Z:+\tml:Z:ref:13:+\tct:Z:fragment")
    assert predicted_spans(part, LENGTHS) == ("no_primer", "ref",
                                              [(12, 312)])
    part = parse_part("300\tfs:Z:-\tfl:Z:u\tol:Z:terminal\tml:Z:ref:1:+"
                      "\tfr:Z:v\tor:Z:terminal\tmr:Z:ref:600:-"
                      "\tct:Z:deletion")
    assert predicted_spans(part, LENGTHS) == (
        "deletion", "ref", [(0, 150), (450, 600)])


def test_agreement_of_a_read(reference, params):
    flank = random_seq(30, 30)
    read = flank + reference.seq + flank
    aln = exact_alignment(reference, read, 30, 0, 600)
    classified = classified_read("r", [aln], {"ref": reference}, params)
    counts: Counter = Counter()
    tags = ("599\tfs:Z:+\tfl:Z:uni12r\tol:Z:terminal\tml:Z:ref:13:+"
            "\tfr:Z:mbtuni-13\tor:Z:internal\tmr:Z:ref:587:-"
            "\ttl:i:30\ttr:i:43")
    predicted = compare_read([tags], classified, LENGTHS, {}, counts)
    assert predicted == [("ref", "terminal+", 12, 587)]
    assert counts["origin", "left", "terminal", "terminal"] == 1
    assert counts["origin", "right", "internal", "terminal"] == 1
    assert counts["position", "left", "0"] == 1
    assert counts["trim", "terminal", "terminus kept"] == 1
    assert counts["trim", "terminal", "whole primer removed"] == 1


def test_coverage_of_the_summary_of_flucut(tmp_path, reference):
    # two classes at 4 positions of a reference of 600 bases
    group = {"name": "sample", "processed": True, "coverage": [{
        "reference": "ref", "length": 600, "positions": [0, 200, 400, 599],
        "depth": {"terminal_plus": [10, 10, 20, 20],
                  "internal_plus": [0, 0, 10, 10],
                  "not_located": [1, 1, 1, 1]}}]}
    path = tmp_path / "flucut_summary.json"
    path.write_text(json.dumps({"min_depth": 50, "groups": [
        group, {"name": "other", "processed": True, "coverage": []}]}))
    section = load_group(str(path), None, "run1_sample")
    assert section["name"] == "sample" and section["min_depth"] == 50
    with pytest.raises(ValueError):
        load_group(str(path), "missing", "sample")
    coverage = read_coverage(section)
    assert list(coverage["ref"]["terminal+"]) == [10, 10, 20, 20]
    assert list(coverage["ref"]["not_located"]) == [1, 1, 1, 1]
    profiles = on_references(coverage, [reference], {})
    assert len(profiles["ref"]["terminal+"]) == 600
    assert profiles["ref"]["terminal+"][0] == 10
    assert profiles["ref"]["terminal+"][300] == 15
    assert profiles["ref"]["internal_5p+"][599] == 10
    assert read_coverage({"coverage": None}) == {}


def test_coverage_on_another_reference(reference):
    # the reference of flucut has 12 bases more at its start
    coverage = {"other": {"positions": np.array([0., 12., 611.]),
                          "terminal+": np.array([4., 4., 4.])}}
    lift = {"other": ("ref", np.arange(612) - 12)}
    profiles = on_references(coverage, [reference], lift)
    assert profiles["ref"]["terminal+"][0] == 4
    assert profiles["ref"]["terminal+"][599] == 4


def test_coverage_of_several_references_is_added(reference):
    # flucut located reads in the chosen reference and in another one
    # of the segment, and names a third without any depth
    coverage = {"empty": {"positions": np.array([0., 599.])},
                "other": {"positions": np.array([0., 12., 611.]),
                          "terminal+": np.array([4., 4., 4.])},
                "ref": {"positions": np.array([0., 599.]),
                        "terminal+": np.array([10., 10.]),
                        "deletion": np.array([1., 1.])}}
    lift = {"empty": ("ref", np.arange(600)),
            "other": ("ref", np.arange(612) - 12)}
    profiles = on_references(coverage, [reference], lift)
    assert profiles["ref"]["terminal+"][300] == 14
    assert profiles["ref"]["deletion"][300] == 1


def test_scores_count_missed_and_false_primers():
    # an end flucut leaves not located or without a primer counts
    # against its call; the mapping has no not-located class, and its
    # undetermined ends are excluded
    origin = {"left": {
        "internal": {"internal": 8, "terminal": 1, "no primer": 1,
                     "undetermined": 2},
        "terminal": {"terminal": 90, "internal": 2, "no primer": 10},
        "not_located": {"internal": 3, "terminal": 4},
        "no primer": {"internal": 7, "terminal": 6},
        "split": {"split differently": 5}}}
    scores = origin_scores(origin)["left"]
    assert scores["called"] == 101
    assert scores["agree"] == 98
    assert scores["internal_precision"] == 8 / 10
    assert scores["internal_recall"] == 8 / 20
    assert scores["terminal_precision"] == 90 / 102
    assert scores["terminal_recall"] == 90 / 101
    assert scores["internal_called"] == 10
    assert scores["internal_measured"] == 20
    assert scores["excluded"] == 2
    assert scores["not_located_called"] == 7
    assert scores["not_located_share"] == 7 / 132
    assert origin_scores({"right": {}})["right"]["internal_recall"] is None


def test_categories_of_the_reads(tmp_path):
    path = tmp_path / "reads.fastq"
    path.write_text("@a x\tfs:Z:+\tct:Z:terminal_5p\nACGT\n+\nIIII\n"
                    "@b\tfs:Z:.\tct:Z:unplaced_fragment\nACGT\n+\nIIII\n"
                    "@c\nACGT\n+\nIIII\n")
    assert read_categories(str(path)) == {
        "a": "terminal_5p", "b": "unplaced_fragment", "c": None}


def test_uni12_primer_at_the_right_end(reference, params):
    """A Uni12-side primer at the right end (tags ff, of, mf) is compared
    with the right end of the mapping, the same physical end."""
    flank = random_seq(30, 31)
    # the genome beyond the place matches the primer's 3' end, as at a
    # site
    reference = replace(reference, seq=reference.seq[:400]
                        + revcomp(UNI12)[:4] + reference.seq[404:])
    template = reference.seq[12:400]
    read = flank + UNI12 + template + revcomp(UNI12) + flank
    aln = exact_alignment(reference, read, 42, 12, 388)
    classified = classified_read("r", [aln], {"ref": reference}, params)
    assert classified.units[0].right.kind == "12"
    counts: Counter = Counter()
    tags = ("412\tfs:Z:+\tfl:Z:uni12r\tol:Z:terminal\tml:Z:ref:13:+"
            "\tff:Z:uni12r\tof:Z:internal\tmf:Z:ref:400:-\tct:Z:terminal_5p")
    compare_read([tags], classified, LENGTHS, {}, counts)
    assert counts["origin", "right", "internal", "internal"] == 1
    assert counts["primer", "right", "ff", "ff"] == 1
    assert counts["position", "right", "0"] == 1
    assert counts["flucut_site", "ref", "right", "12", 400] == 1
    assert counts["category", "terminal_5p", "internal_3p"] == 1
    assert counts["category_by_right_primer", "terminal_5p", "ff",
                  "internal_3p"] == 1
    # the 3' end by the mapping's primer, and the primers of an end both
    # call internal
    assert counts["origin_3p_by_primer", "Uni12", "internal",
                  "internal"] == 1
    assert counts["primer_both_internal", "right", "ff", "ff"] == 1


def test_ends_paired_by_their_place_in_the_read(reference, params):
    """flucut took a read for the minus strand: its left end is at the
    end of the read. The ends are compared by their place in the read,
    under the side the mapping gives them."""
    flank = random_seq(30, 32)
    read = flank + UNI12 + reference.seq[300:] + revcomp(flank)
    aln = exact_alignment(reference, read, 42, 300, 300)
    classified = classified_read("r", [aln], {"ref": reference}, params)
    counts: Counter = Counter()
    # flucut: strand -, so the start of the read is its right end
    tags = "588\tfs:Z:-\tfr:Z:mbtuni-13\tor:Z:internal\tct:Z:internal_3p"
    compare_read([tags], classified, LENGTHS, {}, counts)
    assert counts["origin", "left", "internal", "internal"] == 1
    assert counts["primer", "left", "fr", "fl"] == 1
    assert counts["origin", "right", "no primer", "terminal"] == 1
    assert counts["category", "internal_3p", "internal_5p"] == 1


def test_outputs_with_the_names_before_the_rename(tmp_path):
    """flucut's outputs written before its categories were renamed are
    read with the present names (flucut_names.STORED_NAMES)."""
    stored = parse_part("300\tfs:Z:+\tfl:Z:u\tol:Z:unknown\tct:Z:internal")
    present = parse_part("300\tfs:Z:+\tfl:Z:u\tol:Z:unknown"
                         "\tct:Z:internal_5p")
    assert predicted_spans(stored, LENGTHS) == \
        predicted_spans(present, LENGTHS) == ("internal_5p+", None, [])
    for old, new in (("unknown", "unplaced_fragment"),
                     ("unplaced", "unplaced_amplicon")):
        assert parse_part(f"300\tct:Z:{old}")["ct"] == new
    path = tmp_path / "flucut_summary.json"
    path.write_text(json.dumps({"groups": [{
        "name": "s", "processed": True,
        "written_by_category": {"internal": 5, "unknown": 2},
        "sample": {"segments": [{"segment": 4, "internal": 0.1}]},
        "coverage": [{"reference": "ref", "positions": [0, 599],
                      "depth": {"internal_minus": [3, 3]}}]}]}))
    section = load_group(str(path), None, "s")
    assert section["written_by_category"] == {"internal_5p": 5,
                                              "unplaced_fragment": 2}
    assert section["sample"]["segments"][0] == {
        "segment": 4, "internal_5p": 0.1, "internal": 0.1}
    assert list(read_coverage(section)["ref"]) == ["internal_5p-",
                                                   "positions"]


def test_flanks_of_a_cut_read_are_one_read(tmp_path):
    tags = "fs:Z:+\tfl:Z:uni12r\tol:Z:terminal\tct:Z:deletion"
    path = tmp_path / "reads.fastq"
    path.write_text(
        f"@r_j1 x\t{tags}\tjf:Z:1/2\nACGT\n+\nIIII\n"
        f"@r_j2 x\t{tags}\tjf:Z:2/2\nAC\n+\nII\n"
        f"@s_1_j1 x\t{tags}\tsp:Z:1/2\tjf:Z:1/2\nAAA\n+\nIII\n"
        f"@s_1_j2 x\t{tags}\tsp:Z:1/2\tjf:Z:2/2\nA\n+\nI\n"
        f"@s_2 x\t{tags}\tsp:Z:2/2\nCC\n+\nII\n")
    reads = load_flucut_reads(str(path))
    assert set(reads) == {"r", "s"}
    assert [p.split("\t")[0] for p in reads["r"]] == ["6"]
    assert [p.split("\t")[0] for p in reads["s"]] == ["4", "2"]
    assert len(load_flucut_reads(str(path), by_record=True)) == 5


def test_undetermined_ends_never_enter_the_scores():
    from predictions_eval.agreement import origin_scores
    origin = {"left": {"terminal": {"terminal": 90, "internal": 2,
                                    "undetermined": 7},
                       "internal": {"internal": 8, "undetermined": 3},
                       "no primer": {"no primer": 10, "undetermined": 5}}}
    sc = origin_scores(origin)["left"]
    assert sc["compared"] == 110
    assert sc["excluded"] == 15 and sc["excluded_share"] == 15 / 125
    assert sc["excluded_by_flucut"]["internal"] == 3
    assert sc["internal_recall"] == 8 / 10
    assert sc["internal_fpr"] == 0 / 100
    assert sc["terminal_fpr"] == 2 / 20
    assert sc["terminal_precision"] == 90 / 92


def test_the_stored_spelling_of_the_5p_terminal_category(tmp_path):
    """The category written as `full` is read as `terminal_5p`: in the
    tag, in the counts of the summary, in the depth of a segment and in
    a summary of a comparison laid over the classifier's."""
    assert parse_part("575\tfs:Z:+\tct:Z:full")["ct"] == "terminal_5p"
    path = tmp_path / "reads.fastq"
    path.write_text("@a\tfs:Z:+\tct:Z:full\nACGT\n+\nIIII\n"
                    "@b\tfs:Z:+\tct:Z:terminal_5p\nACGT\n+\nIIII\n")
    assert read_categories(str(path)) == {"a": "terminal_5p",
                                          "b": "terminal_5p"}
    path = tmp_path / "flucut_summary.json"
    path.write_text(json.dumps({"groups": [{
        "name": "s", "processed": True,
        "written_by_category": {"full": 7, "deletion": 1},
        "filtered_by_category": {"full": 2},
        "sample": {"segments": [{"segment": 4, "median_full_depth": 41}]},
        }]}))
    section = load_group(str(path), None, "s")
    assert section["written_by_category"] == {"terminal_5p": 7,
                                              "deletion": 1}
    assert section["filtered_by_category"] == {"terminal_5p": 2}
    assert section["sample"]["segments"][0]["median_terminal_5p_depth"] \
        == 41
    classified = example_summary("one")
    classified["amplicons"]["categories"] = {"full": 3}
    predictions = example_predictions(1.0, "one")
    predictions["flucut"]["category"] = {"full": {"full": 5}}
    predictions["flucut"]["summary"]["written_by_category"] = {"full": 9}
    merged = merge(classified, predictions)
    assert merged["amplicons"]["categories"] == {"terminal_5p": 3}
    assert merged["flucut"]["category"] == {"terminal_5p":
                                            {"terminal_5p": 5}}
    assert merged["flucut"]["summary"]["written_by_category"] \
        == {"terminal_5p": 9}
