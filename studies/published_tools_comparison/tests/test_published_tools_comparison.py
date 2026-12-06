"""Tests of the comparison with the published tools: the readings of the
tools, the categories, the counts by frameshift warning, the truncation
markers, the cleavage tally and the collection of the input."""

import json
import os
import sys

HERE = os.path.dirname(__file__)
sys.path.insert(0, os.path.join(HERE, "..", "scripts"))

import collect_inputs  # noqa: E402
import compare_cleavage  # noqa: E402
import compare_markers as cm  # noqa: E402
import coverage_table  # noqa: E402
import tool_readings as tr  # noqa: E402
import truncation_markers as tm  # noqa: E402
from study_common import load_settings, sample_key  # noqa: E402

SETTINGS = load_settings(os.path.join(HERE, "..", "settings.yaml"))


def write(path, text):
  os.makedirs(os.path.dirname(path), exist_ok=True)
  with open(path, "w") as f:
    f.write(text)


def test_sample_key():
  assert sample_key("run_1/barcode02") == "run_1_barcode02"


def test_classify():
  assert cm.classify(True, "K", ["K"]) == "agree"
  assert cm.classify(True, "K", ["EK"]) == "agree"   # a mixed position
  assert cm.classify(True, "K", ["E"]) == "disagree"
  assert cm.classify(True, "QSG", ["Q", "S", "G"]) == "agree"
  assert cm.classify(True, "QSG", ["Q", "S", "?"]) == "only_flucut"
  assert cm.classify(True, "K", ["-"]) == "only_flucut"
  assert cm.classify(False, "", ["K"]) == "only_tool"
  assert cm.classify(False, "", ["X"]) == "neither"


def test_frameshift_before():
  assert cm.frameshift_before([100], 627, 20) == 1
  assert cm.frameshift_before([1881 + 20], 627, 20) == 1
  assert cm.frameshift_before([1881 + 21], 627, 20) == 0
  assert cm.frameshift_before([], 627, 20) == 0


def test_flumut_tables(tmp_path):
  write(str(tmp_path / "positions.tsv"),
        "sample\tprotein\treference\tmutation\tposition\tresidue\tdetected\n"
        "s1\tPB2\tPB2\tPB2:627K\t627\tE\t0\n"
        "s1\tPB2\tPB2\tPB2:701N\t701\tD\t0\n")
  residues = tr.flumut_residues(str(tmp_path / "positions.tsv"))
  assert residues == {("s1", "PB2", 627): "E", ("s1", "PB2", 701): "D"}
  message = ('"Frameshift detected in sample ""s1"" for protein ""HA1"" '
             'from position 965 to end"')
  stop = ('Premature stop codon detected in sample "s1" for protein '
          '"NS1" at 218')
  write(str(tmp_path / "checks.tsv"),
        "sample\tcheck\tmessage\n"
        f"s1\tFrameshiftCheck\t{message}\n"
        f"s1\tTruncationCheck\t{stop}\n")
  path = str(tmp_path / "checks.tsv")
  assert tr.flumut_checks(path, "FrameshiftCheck") == {("s1", "HA1"): [965]}
  assert tr.flumut_checks(path, "TruncationCheck") == {("s1", "NS1"): [218]}


def test_nextclade_frameshifts():
  row = {"frameShifts": "HA:346-569,NA:10-20"}
  assert tr.nextclade_frameshifts(row, "HA") == [346]
  assert tr.nextclade_frameshifts({"frameShifts": ""}, "HA") == []


def tables(flumut, shifts=None, seq=None, frames=None):
  return {"flumut": flumut, "flumut_shift": shifts or {},
          "nextclade": {"s1": {"frameShifts": frames or ""}},
          "nextclade_seq": seq or {}}


def call(marker, value, verdict="firm", sample="s1"):
  return {"sample": sample, "marker": marker, "value": value,
          "verdict": verdict, "reads": "100"}


def test_compare_call_with_a_frameshift_warning():
  t = tables({("s1", "PB2", 627): "K"}, {("s1", "PB2"): [900]})
  rows, residues = cm.compare_call(call("PB2-627", "E"), SETTINGS, t, None)
  assert [(r["tool"], r["category"], r["frameshift_before"])
          for r in rows] == [("FluMut", "disagree", 1)]
  assert residues["flumut"] == "K" and residues["flucut_reads_value"] == "E"


def test_compare_call_of_the_haemagglutinin_with_both_tools():
  t = tables({("s1", "HA1", 226): "Q", ("s1", "HA1", 227): "S",
              ("s1", "HA1", 228): "G"},
             seq={"s1": "A" * 237 + "QSG"}, frames="HA:346-569")
  rows, residues = cm.compare_call(call("HA-226-228", "QSG"), SETTINGS, t,
                                   None)
  assert [(r["tool"], r["category"]) for r in rows] == [
      ("FluMut", "agree"), ("Nextclade", "agree")]
  assert rows[1]["frameshift_before"] == 1       # 346 <= 3 * 238 + 20
  assert residues["nextclade"] == "QSG"


def test_nextclade_without_a_result():
  rows, _ = cm.compare_call(call("HA-226-228", "QSG"), SETTINGS,
                            tables({}), None)
  assert [(r["tool"], r["category"]) for r in rows] == [
      ("FluMut", "only_flucut"), ("Nextclade", "tool_no_result")]


def test_flucut_readings_from_reads_and_consensus():
  consensus = {("s1", "PB2-627"): {"value_after": "K", "status_after": "ok"},
               ("s2", "PB2-627"): {"value_after": "[EK]",
                                   "status_after": "ok"}}
  few = call("PB2-627", "K", "too few reads")
  assert cm.flucut_readings(few, consensus, SETTINGS) == [
      ("reads", "K", "too few reads", False),
      ("consensus", "K", "ok", True)]
  mixed = call("PB2-627", "E", sample="s2")
  assert cm.flucut_readings(mixed, consensus, SETTINGS)[1][3] is False
  assert len(cm.flucut_readings(few, None, SETTINGS)) == 1


def comparison_row(category, shift, verdict="firm", source="reads"):
  return {"tool": "FluMut", "marker": "PB2-627", "flucut_source": source,
          "sample": "s", "flucut_value": "", "flucut_verdict": verdict,
          "tool_value": "", "frameshift_before": shift,
          "category": category}


def test_agreement_by_frameshift_warning():
  rows = [comparison_row("agree", 0), comparison_row("agree", 0),
          comparison_row("disagree", 1), comparison_row("disagree", 0),
          comparison_row("only_tool", 0, "too few reads"),
          comparison_row("tool_no_result", "")]
  by = {r["subset"]: r for r in cm.agreement_rows(rows, SETTINGS)}
  assert (by["all"]["agree"], by["all"]["disagree"]) == (2, 2)
  assert by["all"]["percent_agree"] == "50.0"
  assert (by["no_frameshift"]["agree"], by["no_frameshift"]["disagree"]) \
      == (2, 1)
  assert by["no_frameshift"]["too_few_reads"] == 1
  assert by["frameshift"]["disagree"] == 1
  assert by["all"]["tool_no_result"] == 1
  assert by["frameshift"]["tool_no_result"] == 0


def test_truncation_readings():
  ns1 = SETTINGS["truncation_markers"]["NS1-tail"]
  pb1 = SETTINGS["truncation_markers"]["PB1-F2"]
  assert tm.flucut_reading(ns1, {"value": "ESEV*"}) == "full"
  assert tm.flucut_reading(ns1, {"value": "T*"}) == "truncated"
  assert tm.flucut_reading(ns1, {"value": ""}) == ""
  assert tm.flucut_reading(
      pb1, {"value": "37", "reference_value": "90"}) == "truncated"
  assert tm.flucut_reading(
      pb1, {"value": "90", "reference_value": "90"}) == "full"


def test_truncation_row_and_summary():
  c = {"sample": "s_1", "marker": "PB1-F2", "value": "37",
       "verdict": "firm", "reference_value": "90"}
  rule = SETTINGS["truncation_markers"]["PB1-F2"]
  row = tm.long_row(c, rule, {("s_1", "PB1-F2"): [38]}, {}, None)
  assert row["flumut_reading"] == "truncated" and row["same_length"] == 1
  summary = tm.summary_rows([row, row], SETTINGS)
  assert summary[0]["samples"] == 2 and summary[0]["flucut_reported"] == 1


def test_cleavage_tally(tmp_path):
  for kind, call in (("aligned", "present"), ("raw", "absent")):
    nodes = {"s_1_HA": {"furin_cleavage_motif": call}}
    write(str(tmp_path / "cleavage" / f"{kind}_furin.json"),
          json.dumps({"nodes": nodes}))
    nodes = {"s_1_HA": {"cleavage_site_sequence": "RRKR"}}
    write(str(tmp_path / "cleavage" / f"{kind}_seq.json"),
          json.dumps({"nodes": nodes}))
  scripts = [compare_cleavage.script_calls(str(tmp_path), k)
             for k in ("aligned", "raw")]
  flucut = {"sample": "s/1", "protein": "RRKR", "reads_as": "multibasic",
            "verdict": "firm", "reads": "10", "support": "0.9"}
  nextclade = {"s_1": {"cleavage_site": "HA:341:RRKR",
                       "polybasic_cleavage_site": "HA:341:RRKR"}}
  row = compare_cleavage.comparison_row(flucut, scripts, nextclade, None, "")
  assert row["script_aligned_call"] == "present"
  assert row["script_unaligned_call"] == "absent"
  assert row["nextclade_polybasic"] == "yes"
  tally = compare_cleavage.tally_rows([row])
  wanted = [t for t in tally if t["comparison"] == "flucut_verdict_vs_script"]
  assert wanted[0]["label"] == "multibasic (firm) / present"
  assert len({t["comparison"] for t in tally}) == 5


def test_coverage_marks_the_markers_no_tool_reads():
  assert coverage_table.coverage_row("NA-stalk", SETTINGS)["flumut"] == "-"
  row = coverage_table.coverage_row("HA-226-228", SETTINGS)
  assert row["nextclade"].startswith("residues 238")
  row = coverage_table.coverage_row("NS1-tail", SETTINGS)
  assert row["flumut"] == "truncation check of NS1"


def test_collect_inputs(tmp_path):
  irma = tmp_path / "irma"
  for n, seq in ((1, "AAAA"), (4, "CCCC")):
    write(str(irma / "amended_consensus" / f"run_{n}.fa"),
          f">run_{n}\n{seq[:2]}\n{seq[2:]}\n")
  flucut = tmp_path / "flucut"
  summary = {"groups": [{
      "sample": {"subtype": "H5N1", "subtype_reads": {
          "ha": {"leading": "H5"}, "na": {"leading": "N1"}}},
      "markers": [{"name": "PB2-627", "value": "E", "verdict": "firm",
                   "reads": 50, "support": 0.9, "reference_value": "E"}],
      "cleavage_site": {"protein": "RRKR", "reads_as": "multibasic",
                        "verdict": "firm"}}]}
  write(str(flucut / "flucut_summary.json"), json.dumps(summary))
  rows = tmp_path / "rows.tsv"
  write(str(rows), f"run/bc01\t{flucut}\t{irma}\n")
  work, results = tmp_path / "work", tmp_path / "results"
  os.makedirs(work)
  os.makedirs(results)
  collect_inputs.main([str(rows), os.path.join(HERE, "..", "settings.yaml"),
                       str(work), str(results)])
  assert (work / "all_consensus.fasta").read_text() == \
      ">run_bc01_PB2\nAAAA\n>run_bc01_HA\nCCCC\n"
  assert (work / "ha_consensus.fasta").read_text() == \
      ">run_bc01_HA\nCCCC\n"
  samples = (results / "samples.tsv").read_text().splitlines()
  assert samples[1].split("\t") == [
      "run/bc01", "run_bc01", "H5N1", "H5", "N1", "2", "2,3,5,6,7,8"]
  calls = (results / "flucut_marker_calls.tsv").read_text().splitlines()
  assert calls[1].split("\t")[:4] == ["run/bc01", "PB2-627", "E", "firm"]
