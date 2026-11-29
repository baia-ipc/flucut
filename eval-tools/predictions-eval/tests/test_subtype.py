"""The subtype of flucut against the mapping and IRMA, and the
verdict."""

from predictions_eval.report_subtype import subtype_card
from predictions_eval.subtype import subtype_comparison
from predictions_eval.summary import merge
from predictions_example import (SAMPLE, example_comparison,
                                 example_predictions)
from report_example import example_subtype, example_summary


def test_subtype_confirmed():
    subtype = example_comparison("H5N1")
    assert subtype["status"] == "same"
    assert subtype["text"] == "Subtype H5N1: confirmed by the mapping"
    assert subtype["mapping"] == "H5N1" and subtype["irma"] == {
        "IRMA": "H5N1"}
    # another reference for an internal gene is not another subtype
    pb2 = subtype["segments"][0]
    assert pb2["same_reference"] is False
    assert pb2["flucut_reference_subtype"] == "H5N1"


def test_subtype_different():
    subtype = example_comparison("H7N1")
    assert subtype["status"] == "different"
    assert subtype["text"] == "Subtype: flucut H7N1, mapping H5N1"
    assert subtype["genes"]["HA"]["status"] == "different"
    assert subtype["genes"]["NA"]["status"] == "same"


def test_subtype_cannot_be_told():
    # too few reads on HA: not confirmed, although the H is the same
    subtype = example_comparison("H5N1", ha_reads=5)
    assert subtype["status"] == "unknown"
    assert subtype["text"] == \
        "Subtype: cannot be told (HA 5 mapped reads)"
    # flucut assigned none, or no N
    assert example_comparison(None)["status"] == "unknown"
    assert example_comparison("H5N?")["status"] == "unknown"
    # a wrong N is different, whatever the reads on HA
    assert example_comparison("H5N2", ha_reads=5)["status"] == "different"


def test_subtype_card():
    classified = example_summary()
    classified["subtype"] = example_subtype(other_h=12)
    predictions = example_predictions()
    predictions["subtype"] = subtype_comparison(
        classified["subtype"], {**SAMPLE, "subtype": "H7N1"}, {})
    page = subtype_card(merge(classified, predictions))
    assert "✕ Subtype: flucut H7N1, mapping H5N1" in page
    assert "✕ different" in page and "✓ same" in page
    assert "H7: 12" in page and "· other reference" in page
    assert "ha5 (H5N1)" in page
    assert subtype_card({}) == ""
