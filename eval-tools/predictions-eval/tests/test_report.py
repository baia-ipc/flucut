"""The agreement checks and the pages written from a comparison."""

import json

from predictions_eval.agreement import (grade, origin_table, sample_checks,
                                        segment_rows, verdict)
from predictions_eval.overview import write_overview
from predictions_eval.report import write_report
from predictions_eval.segment_coverage import write_segment_coverage
from predictions_example import (example_comparison, example_merged,
                                 example_predictions)
from report_example import example_summary


def test_states_of_a_measure():
    assert grade("same", 0.995, 100) == "ok"
    assert grade("same", 0.96, 100) == "warn"
    assert grade("same", 0.5, 100) == "bad"
    assert grade("same", 0.5, 5) == "na"       # too few cases
    assert grade("primer_left", 0.01, 100) == "ok"
    assert grade("primer_left", 0.5, 100) == "bad"
    assert grade("depth_ratio", 1.05) == "ok"
    assert grade("depth_ratio", 0.8) == "warn"
    assert grade("depth_ratio", None) == "na"


def test_checks_of_a_sample():
    s = example_merged()
    checks = {(c.label, c.end): c for c in sample_checks(s)}
    same = checks["same origin", "left"]
    assert same.cases == 997 and same.share == 995 / 997
    found = checks["internally primed ends found", "left"]
    assert found.cases == 102 and found.status == "ok"
    assert checks["primer bases left", None].status == "ok"
    origin = checks["same read origin", None]
    assert origin.cases == 1100 and origin.share == 1070 / 1100
    table = origin_table(s["flucut"]["category"])
    assert table["full"]["del"] == 20 and table["oth"]["full"] == 10
    split = checks["same number of amplicons in the read", None]
    assert split.cases == 1092 and split.share == 1090 / 1092
    rows = segment_rows(s)
    assert rows[0]["same_state"] and rows[0]["status"] == "ok"
    assert verdict(list(checks.values()), rows)[0] == "ok"
    assert verdict(list(checks.values()), rows,
                   example_comparison("H7N1"))[0] == "bad"


def test_depth_which_differs():
    s = example_merged(scale=0.5)
    rows = segment_rows(s)
    assert rows[0]["status"] == "bad" and rows[0]["ratio"] < 0.6
    status, text = verdict(sample_checks(s), rows)
    assert status == "bad" and "outside their limits" in text


def test_merge_leaves_the_classification_unchanged():
    s = example_summary()
    merged = example_merged()
    assert s == example_summary() and "flucut" not in s
    assert merged["internal_sites"][0]["flucut_reads"] == 90
    assert merged["complete_amplicons"][0]["flucut"]["amplicons"] == 990
    assert merged["coverage"]["r"]["measured"] == s["coverage"]["r"][
        "measured"]


def test_report_of_a_sample(tmp_path):
    path = tmp_path / "predictions_report.html"
    write_report(example_summary(), example_predictions(), str(path),
                 "../classifier/classifier_report.html")
    page = path.read_text()
    for part in ("flucut and the mapping", "Agreement by measure",
                 "Agreement by segment", "The sample, measured and by "
                 "flucut", "Internal priming sites", "measured (mapping)",
                 "predicted (flucut)", "All numbers", "Terms used",
                 "classifier_report.html", "<th>flucut reads</th>"):
        assert part in page
    assert "✓ flucut agrees with the mapping" in page
    # the reads by origin, flucut: internal_3p with the internally
    # primed, the unplaced with the other reads
    assert "internally primed" in page and "106" in page
    assert "✓ Subtype H5N1: confirmed by the mapping" in page
    assert page.count('class="seg"') == 1


def test_report_with_the_summary_of_flucut_only(tmp_path):
    predictions = example_predictions()
    for key in ("origin", "category", "split", "trim", "written",
                "position", "primer_bases_left"):
        predictions["flucut"][key] = {}
    path = tmp_path / "predictions_report.html"
    write_report(example_summary(), predictions, str(path), "c.html")
    page = path.read_text()
    assert "only its summary is compared" in page
    assert "predicted (flucut)" in page
    assert "<th>flucut reads</th>" not in page


def _directories(tmp_path) -> list[str]:
    paths = []
    for name, scale in (("one", 1.0), ("two", 0.5)):
        classifier = tmp_path / "classifier" / name
        classifier.mkdir(parents=True)
        (classifier / "classifier_summary.json").write_text(
            json.dumps(example_summary(name)))
        predictions = example_predictions(scale, name)
        predictions["inputs"]["classifier"] = str(classifier)
        directory = tmp_path / name
        directory.mkdir()
        (directory / "predictions_summary.json").write_text(
            json.dumps(predictions))
        paths.append(str(directory))
    return paths


def test_overview(tmp_path):
    write_overview(_directories(tmp_path), str(tmp_path), reports=True)
    lines = (tmp_path / "overview.tsv").read_text().splitlines()
    assert lines[0].split("\t")[:2] == ["sample", "reads"]
    assert len(lines) == 3 and lines[1].startswith("one\t1200\t")
    page = (tmp_path / "overview.html").read_text()
    assert '<a href="one/predictions_report.html">one</a>' in page
    assert "✓ agrees" in page and "✕ differs" in page
    assert lines[0].split("\t")[-4:] == [
        "subtype_flucut", "subtype_mapping", "subtype_irma",
        "subtype_status"]
    assert lines[1].split("\t")[-4:] == ["H5N1", "H5N1", "H5N1", "same"]
    assert page.count("✓ same") == 2
    assert (tmp_path / "two" / "predictions_report.html").exists()


def test_segment_coverage_page(tmp_path):
    """The page of one segment has a strip per sample."""
    paths = _directories(tmp_path)
    page = open(write_segment_coverage(paths, str(tmp_path), "HA")).read()
    assert page.count('class="seg"') == 2
    assert "<b>one</b>" in page and "<b>two</b>" in page
    assert page.count("predicted (flucut)") == 2
    page = open(write_segment_coverage(paths, str(tmp_path), "NA")).read()
    assert page.count('class="seg"') == 0
    assert "No reads map to this segment in: one, two." in page
