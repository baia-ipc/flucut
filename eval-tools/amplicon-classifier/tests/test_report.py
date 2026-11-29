"""The measures of the depth, the plots and the report of a sample."""

import numpy as np

from amplicon_classifier.origins import (MEASURED_ORIGIN, depth_stats,
                                         low_intervals)
from amplicon_classifier.plots import coverage_plot, length_plot
from amplicon_classifier.report import write_report
from report_example import example_summary


def test_depth_of_a_segment():
    profiles = {"terminal+": [60] * 80 + [10] * 20,
                "terminal-": [20] * 100, "internal+": [0] * 100,
                "deletion": [20] * 50 + [0] * 50}
    stats = depth_stats(profiles, MEASURED_ORIGIN, 50, 0.9)
    assert stats["state"] == "partial" and stats["well_covered"] == 0.8
    assert stats["covered"] == 1.0 and stats["internal"] == 0.0
    assert stats["deletion"] == 1000 / 8000
    assert stats["minus_strand"] == 2000 / 7000
    assert low_intervals(profiles, 50) == [(80, 100)]
    assert depth_stats({"terminal+": [0] * 10}, MEASURED_ORIGIN)["state"] \
        == "missing"
    assert depth_stats({"terminal+": [50] * 10}, MEASURED_ORIGIN)["state"] \
        == "complete"


def test_plots():
    depth = {"full": np.full(400, 100.0), "del": np.full(400, 20.0)}
    svg = coverage_plot(depth, 400, 150, 50, [(10, 30)], {"IRMA": [90] * 400},
                        site=201)
    assert svg.count("<polygon") == 2 and 'class="c-low"' in svg
    assert ">201</text>" in svg and 'class="depth d0"' in svg
    svg = length_plot([0] * 19 + [5] + [0] * 19 + [20], [0] * 39 + [18],
                      10, 400)
    assert svg.count('class="c-short"') == 1
    assert svg.count('class="c-full"') == 1 and "polyline" in svg


def test_report_of_a_sample(tmp_path):
    path = tmp_path / "classifier_report.html"
    write_report(example_summary(), str(path))
    page = path.read_text()
    for part in ("The sample, measured", "Subtype: H5N1",
                 "Internal priming sites", "All numbers", "Terms used"):
        assert part in page
    for part in ("flucut and the mapping", "predicted (flucut)",
                 "Reads assembled by IRMA"):
        assert part not in page
    assert page.count('class="seg"') == 1
