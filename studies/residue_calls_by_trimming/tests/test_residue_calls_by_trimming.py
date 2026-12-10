"""Tests of the outcomes at the primed residue, the collection of the
samples' tables from a small dataset, the progress table and the
bundle of the report."""

import json
import os
import sys
import zipfile

import pandas as pd
import pytest

sys.path.insert(0, os.path.join(os.path.dirname(__file__), "..", "scripts"))

import bundle_report  # noqa: E402
import outcomes  # noqa: E402
import report_data  # noqa: E402
import step_times  # noqa: E402

RULES = outcomes.Rules(
    true="I", primed="K", codons=("ATA", "AAA"), min_depth_at_site=20,
    low_depth=50, low_read_quality=13, min_reads_at_site=10,
    min_fraction_true=0.8, max_fraction_primed=0.2)
SITE = {"gene": "HA", "residue": 351, "motif": [346, 352],
        "codons": ["AAA", "ATA"], "primed_codon": "AAA", "record": "ref"}
SETTINGS = """
title: test
thresholds: {min_depth_at_site: 20, low_depth: 50, low_read_quality: 13,
  min_reads_at_site: 10, min_fraction_true: 0.8, max_fraction_primed: 0.2,
  mixed_fraction: [0.2, 0.8], primer_fraction: 0.2, low_median_depth: 50}
remarks_by_reads_source: {porechop: from Porechop}
remarks_by_note: {typo: barcode typo in the sheet}
site_motif: G[LI]FGA[A-Z]A
selection_labels: {artefact: artefact sample, spare_control: not selected}
"""


def test_outcomes_by_calls():
  o = RULES.outcome
  assert o("artefact", "K", "I")[0] == "fixed"
  assert o("artefact", "K", "K")[0] == "still wrong"
  assert o("artefact", "I", "K")[0] == "broken"
  assert o("artefact", "I", "I") == (
      "unchanged correct", "artefact not reproduced by this run")
  assert o("control", "I", "K")[0] == "broken control"
  assert o("control", "I", "I") == ("unchanged correct", "")
  assert o("control", "K", "I")[0] == "fixed"
  assert o("conflict", "K", "I")[0] == "needs review"
  assert o("artefact", "K", "N")[0] == "needs review"


def test_mixed_call_before_counts_as_primed():
  result, reason = RULES.outcome("artefact", "I/K", "I", None, 0.4)
  assert result == "fixed"
  assert reason == "mixed I/K without flucut (40% K)"
  assert RULES.outcome("artefact", "I/K", "I/K")[0] == "needs review"


def test_artefact_removed_when_reads_are_true_residue():
  reads = {"reads_at_codon": 50, "fraction_I": 0.9, "fraction_K": 0.05}
  result, reason = RULES.outcome("artefact", "K", "", reads)
  assert result == "artefact removed, no call"
  assert reason.startswith("with flucut 90% of 50 reads at the site")
  reads["reads_at_codon"] = 5
  assert RULES.outcome("artefact", "K", "", reads)[0] == "failed"
  assert RULES.outcome("artefact", "", "I")[1] == "no call without flucut"


def test_figure_labels_name_the_codons():
  labels = RULES.figure_labels()
  assert labels["fixed"] == "fixed: AAA (K) or AWA (I or K) → ATA (I)"
  assert labels["broken"] == "broken: ATA (I) → AAA (K)"
  assert set(labels) == set(outcomes.OUTCOMES)


def test_clopper_pearson():
  low, high = outcomes.clopper_pearson(0, 10)
  assert low == 0.0 and 0.25 < high < 0.35
  assert outcomes.clopper_pearson(0, 0)[0] != outcomes.clopper_pearson(
      0, 0)[0]


def test_performance_rates():
  s = pd.DataFrame({
      "role": ["artefact", "artefact", "control", "control"],
      "no_flucut_aa": ["K", "I/K", "I", "I"],
      "flucut_aa": ["I", "K", "I", None],
      "outcome": ["fixed", "still wrong", "unchanged correct", "failed"]})
  perf = report_data.performance(s, RULES).set_index("measure")
  assert perf.loc["fix rate", ["successes", "samples"]].tolist() == [1, 2]
  assert perf.loc["preservation rate", ["successes", "samples"]].tolist() \
      == [1, 1]
  assert perf.loc["samples analysed", "successes"] == 3
  assert "called K or I/K" in perf.loc["fix rate", "definition"]


def test_wall_clock_time_from_a_log(tmp_path):
  log = tmp_path / "step.log"
  log.write_text("Elapsed (wall clock) time (h:mm:ss or m:ss): 1:02:03.5\n")
  assert step_times.wall_seconds(str(log)) == 3723.5
  assert step_times.wall_seconds(str(tmp_path / "none.log")) is None
  assert step_times.fmt(90) == "2m" and step_times.fmt(3900) == "1h05"


def test_bundle_rewrites_links_and_packs_run_reports(tmp_path):
  out = tmp_path / "out"
  runs = tmp_path / "stored" / "run1" / "flucut_batch"
  runs.mkdir(parents=True)
  (runs / "flucut_report.html").write_text("report")
  (runs / "flucut_dashboard.html").write_text("dashboard")
  out.mkdir()
  report = out / "r.html"
  report.write_text('<meta http-equiv="x"><a href="../stored/run1/'
                    'flucut_batch/flucut_report.html">r</a>')
  bundle_report.main(str(report), str(out / "bundle.zip"))
  with zipfile.ZipFile(out / "bundle.zip") as z:
    names = sorted(z.namelist())
    page = z.read("bundle/r.html").decode()
  assert names == ["bundle/r.html", "bundle/runs/run1/flucut_dashboard.html",
                   "bundle/runs/run1/flucut_report.html"]
  assert 'href="runs/run1/flucut_report.html"' in page

CLASSIFIER = {
    "references": [{"name": "R1", "gene": "HA", "amplicons": 5}],
    "coverage": {"R1": {"measured": {"terminal+": [1, 2, 3],
                                     "internal_5p+": [0, 1, 1],
                                     "deletion": [0, 0, 2]}}}}


@pytest.fixture
def dataset(tmp_path, monkeypatch):
  """Two samples with the outputs the collection reads."""
  import study_context
  study_context.dataset.cache_clear()
  study_context.settings.cache_clear()
  header = ["sample", "run", "barcode", "role", "host", "selection",
            "reads_source", "reads_1", "flucut_dir", "classifier_dir",
            "predictions_dir", "irma_comparison_dir", "site_dir",
            "consensus_dir", "irma_dir", "irma_untrimmed_dir", "log_dir"]
  samples = []
  for name, role in (("run1/barcode01", "artefact"),
                     ("run1/barcode02", "control")):
    base = tmp_path / "out" / name
    for sub in ("flucut", "classifier", "irma/a", "irma/b", "site",
                "consensus"):
      (base / sub).mkdir(parents=True)
    (base / "consensus" / "segments.tsv").write_text("pair\n")
    (base / "flucut" / "flucut_summary.json").write_text(json.dumps({
        "all": {"reads": {"in": 10, "written": 9},
                "written_by_category": {"full": 5, "internal": 2,
                                        "deletion": 1, "other": 1},
                "sample": {"subtype": "H5N1"},
                "read_quality": {"input": {"median": 15}}}}))
    (base / "classifier" / "classifier_summary.json").write_text(
        json.dumps(CLASSIFIER))
    primed = "K" if role == "artefact" else "I"
    rows = ["sample_id\tlabel\taa\tfraction_K\tfraction_I\treads_at_codon"
            "\tmedian_depth"]
    for label, aa in (("no_flucut", primed), ("flucut", "I")):
      rows.append(f"{name}\t{label}\t{aa}\t{1 if aa == 'K' else 0}\t"
                  f"{0 if aa == 'K' else 1}\t30\t100")
    (base / "site" / "ha_site.tsv").write_text("\n".join(rows) + "\n")
    samples.append([name, "run1", name[-9:], role, "", "sel", "src",
                    "reads.fq", str(base / "flucut"),
                    str(base / "classifier"), str(base / "predictions"),
                    str(base / "irma_comparison"), str(base / "site"),
                    str(base / "consensus"), str(base / "irma/a"),
                    str(base / "irma/b"), str(tmp_path / "logs" / name)])
  irma = tmp_path / "out" / "run1/barcode01" / "irma_comparison"
  irma.mkdir()
  (irma / "irma_summary.json").write_text(json.dumps({"runs": [
      {"label": "IRMA", "depth": {"R1": [4, 4, 4]}},
      {"label": "flucut_IRMA", "depth": {"R1": [5, -1, 5]}}]}))
  (tmp_path / "samples.tsv").write_text("\n".join(
      "\t".join(r) for r in [header] + samples) + "\n")
  manifest = ["sample_id\tisolate\thost\tin_old_analysis\t"
              "notes\tselected"]
  for r in samples:
    manifest.append(f"{r[0]}\tisolate {r[0]}\t\tno\ta typo\tyes")
  (tmp_path / "manifest.tsv").write_text("\n".join(manifest) + "\n")
  (tmp_path / "dataset.yaml").write_text(
      "name: t\nsamples: samples.tsv\nresources:\n"
      "  sample_sheet_manifest: manifest.tsv\n"
      f"pipeline:\n  site: {json.dumps(SITE)}\n")
  (tmp_path / "settings.yaml").write_text(SETTINGS)
  monkeypatch.setenv("FLUCUT_DATA", str(tmp_path))
  monkeypatch.setenv("DATASET", str(tmp_path / "dataset.yaml"))
  monkeypatch.setenv("SETTINGS", str(tmp_path / "settings.yaml"))
  return tmp_path


def test_collect_results_from_a_small_dataset(dataset):
  import collect_results
  out = dataset / "summary"
  collect_results.collect_results(str(out))
  table = pd.read_csv(out / "samples.tsv", sep="\t", keep_default_na=False)
  assert table.set_index("sample_id").outcome.to_dict() == {
      "run1/barcode01": "fixed", "run1/barcode02": "unchanged correct"}
  assert "barcode typo in the sheet" in table.remarks[0]
  classes = pd.read_csv(out / "flucut_classes.tsv", sep="\t")
  assert classes.loc[0, ["full", "internal", "deletion", "other"]] \
      .tolist() == [5, 2, 1, 1]
  assert classes.loc[0, "cat_internal_5p"] == 2   # stored name "internal"
  assert classes.loc[0, "cat_terminal_5p"] == 5   # stored name "full"
  progress = pd.read_csv(out / "progress.tsv", sep="\t",
                         keep_default_na=False)
  assert progress.loc[0, "flucut"] == "✓"
  assert progress.loc[0, "classifier"] == "✓"
  assert len(pd.read_csv(out / "site_calls.tsv", sep="\t")) == 4


def test_a_sample_with_a_missing_step_is_left_out(dataset):
  import collect_results
  os.remove(dataset / "out" / "run1/barcode02" / "site" / "ha_site.tsv")
  collect_results.collect_results(str(dataset / "summary"))
  table = pd.read_csv(dataset / "summary" / "samples.tsv", sep="\t")
  assert list(table.sample_id) == ["run1/barcode01"]


def test_coverage_is_read_from_the_classifier_and_irma_summaries(dataset):
  import collect_results
  out = dataset / "summary"
  collect_results.collect_results(str(out))
  cov = pd.read_csv(out / "ha_coverage.tsv.gz", sep="\t")
  one = cov[cov.sample_id == "run1/barcode01"]
  assert one.measured_total.tolist() == [1, 3, 6]
  assert one.measured_internal_5p.tolist() == [0, 1, 1]
  assert one.measured_internal_3p.tolist() == [0, 0, 0]
  assert one.irma_no_flucut.tolist() == [4, 4, 4]
  assert one.irma_flucut.isna().tolist() == [False, True, False]
  assert set(cov.sample_id) == {"run1/barcode01", "run1/barcode02"}


def test_flucut_subtype_is_read_from_the_flucut_summary(dataset):
  import collect_results
  out = dataset / "summary"
  collect_results.collect_results(str(out))
  named = pd.read_csv(out / "flucut_subtypes.tsv", sep="\t",
                      keep_default_na=False)
  assert named.subtype.tolist() == ["H5N1", "H5N1"]
  subtypes = pd.read_csv(out / "subtypes.tsv", sep="\t",
                         keep_default_na=False)
  assert subtypes.flucut.tolist() == ["H5N1", "H5N1"]
