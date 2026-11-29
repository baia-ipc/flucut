"""The subtype of the mapping."""

from amplicon_classifier.report_subtype import subtype_card
from amplicon_classifier.subtype import part, subtype_of
from report_example import example_subtype


def test_subtype_named_by_a_reference():
    assert subtype_of("Influenza A virus (A/swan/Germany/1/2025(H5N1)) "
                      "segment 4 hemagglutinin (HA) gene") == "H5N1"
    assert subtype_of("A/x/1/2020(H10N8) segment 6") == "H10N8"
    assert subtype_of("test virus segment 4") is None
    assert part("H10N8", "H") == "H10" and part("H5N?", "N") is None
    assert part(None, "H") is None


def test_subtype_of_the_mapping():
    subtype = example_subtype(other_h=12)
    assert subtype["measured"] == "H5N1"
    ha = subtype["genes"]["HA"]
    assert ha["reads"] == 500 and ha["other"] == {"type": "H7", "reads": 12}
    assert subtype["segments"][0]["reference_subtype"] == "H7N9"
    few = example_subtype(ha_reads=5)
    assert few["measured"] == "H?N1" and few["genes"]["HA"]["closest"] == \
        "H5"


def test_subtype_card():
    page = subtype_card({"subtype": example_subtype(other_h=12)})
    assert "Subtype: H5N1" in page and "H7: 12" in page
    assert "ha5 (H5N1)" in page
    assert subtype_card({}) == ""
