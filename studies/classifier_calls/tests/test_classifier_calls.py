"""Tests of the classifier comparison: naming the consensus, reading the
calls, comparing the arms."""

import os
import sys

sys.path.insert(0, os.path.join(os.path.dirname(__file__), "..", "scripts"))

import arm_totals  # noqa: E402
import compare_arms  # noqa: E402
import consensus_fasta  # noqa: E402
import cross_tabulate  # noqa: E402
import pair_arms  # noqa: E402
import parse_calls  # noqa: E402

PAIRS = {"trim": ("raw", "flucut")}


def test_pathotype():
  p = parse_calls.pathotype
  assert p("HA:341:RRRKKR") == "polybasic"
  assert p("HA:341:RRR-KR") == "polybasic"
  assert p("HA:341:PQRETR") == "monobasic"
  assert p("HA:341:RRXKKR") == "unreadable"
  assert p("") == "no site"
  assert p("HA:341:PQRKTR", polybasic=3) == "polybasic"


def write_irma(folder, plain, amended):
  """An IRMA output; <amended>: segment number -> sequence."""
  os.makedirs(os.path.join(folder, "amended_consensus"))
  for name, seq in plain.items():
    with open(os.path.join(folder, f"{name}.fasta"), "w") as f:
      f.write(f">{name}\n{seq}\n")
  for n, seq in amended.items():
    path = os.path.join(folder, "amended_consensus", f"run_{n}.fa")
    with open(path, "w") as f:
      f.write(f">run_{n}\n{seq}\n")


def test_name_segments(tmp_path):
  irma = str(tmp_path / "irma")
  # segments 1, 2 and 4 assembled; PB2 and PB1 have the same length
  write_irma(irma, {"A_PB2": "ACGTACGT", "A_PB1": "TTTTACGA",
                    "A_HA_H5": "ACGTAC"},
             {1: "ACGTNNGT", 2: "TTTTNCGA", 4: "ACGNAC"})
  named = consensus_fasta.name_segments(irma)
  assert [(r, s) for r, s, _ in named] == [
      ("A_PB2", "PB2"), ("A_PB1", "PB1"), ("A_HA_H5", "HA")]
  plain = consensus_fasta.name_segments(irma, "plain")
  assert [s for _, s, _ in plain] == ["HA", "PB1", "PB2"]


def test_name_segments_of_an_incomplete_run(tmp_path):
  irma = str(tmp_path / "irma")
  write_irma(irma, {"A_PB1": "TTTTACGA", "A_HA_H5": "ACGTAC"},
             {2: "TTTTNCGA", 4: "ACGNAC"})
  assert [s for _, s, _ in consensus_fasta.name_segments(irma)] == [
      "PB1", "HA"]


def test_arm_rows():
  pairs = [dict(pair="trim", arm_1="raw", arm_2="flucut",
                column_1="a", column_2="b")]
  samples = [{"sample": "r1/bc01", "run": "r1", "a": "", "b": ""},
             {"sample": "r1/bc02", "run": "r1", "a": "", "b": ""}]
  rows = pair_arms.arm_rows(pairs, samples)
  assert [(r["sample_key"], r["arm"]) for r in rows] == [
      ("t001", "raw"), ("t001", "flucut"), ("t002", "raw"),
      ("t002", "flucut")]
  assert all(r["irma"] == "" and r["role"] == "" for r in rows)


def sample(key, arm, **calls):
  row = dict(pair="trim", sample_key=key, sample_id=key, run="", barcode="",
             role="", arm=arm, clade="2.3.4.4b", cleavage_site="RRRKKR",
             pathotype="polybasic", nextclade_qc="good", vadr_ha_group="",
             flumut_marker_list="PB2:627K", vadr_segments="2",
             vadr_pass="2")
  row.update(calls)
  return row


def segment(key, arm, name, verdict, alerts="", fatal=""):
  return dict(pair="trim", sample_key=key, arm=arm, segment=name,
              vadr=verdict, alerts=alerts, fatal_alerts=fatal)


def test_compare():
  samples = [sample("t001", "raw", nextclade_qc="bad"),
             sample("t001", "flucut"),
             sample("t002", "raw", flumut_marker_list="PB2:627K|NP:52H"),
             sample("t002", "flucut")]
  segments = [segment("t001", "raw", "PA", "FAIL", "fsthicnf", "fsthicnf"),
              segment("t001", "flucut", "PA", "PASS"),
              segment("t002", "raw", "PA", "PASS"),
              segment("t002", "flucut", "PA", "PASS")]
  differences, counts = compare_arms.compare(samples, segments, PAIRS)
  changed = {r["call"]: r["changed"] for r in counts}
  assert changed["clade"] == 0
  assert changed["nextclade_qc"] == 1
  assert changed["vadr_pass_set"] == 1
  assert changed["vadr_fatal_set"] == 1
  assert changed["flumut_marker_list"] == 1
  markers = [d for d in differences if d["call"] == "flumut_marker_list"]
  assert markers[0]["only_in_1"] == "NP:52H"
  assert markers[0]["only_in_2"] == ""


def test_only():
  assert compare_arms.only("a,b,c", "b", ",") == "a,c"
  assert compare_arms.only("good", "bad", "") == "good"
  assert compare_arms.only("good", "good", "") == ""


def test_item_changes():
  rows = [dict(pair="trim", arm="raw", sample_key="t001", marker="m1"),
          dict(pair="trim", arm="flucut", sample_key="t002", marker="m1"),
          dict(pair="trim", arm="raw", sample_key="t002", marker="m2"),
          dict(pair="trim", arm="flucut", sample_key="t002", marker="m2")]
  out = compare_arms.item_changes(rows, "marker", PAIRS)
  assert len(out) == 1
  assert (out[0]["lost_samples"], out[0]["gained_samples"]) == ("t001",
                                                                "t002")


def test_arm_totals():
  samples = [sample("t001", "raw", pathotype="unreadable", clade="none")]
  segments = [segment("t001", "raw", "PA", "PASS"),
              segment("t001", "raw", "HA", "FAIL")]
  markers = [dict(pair="trim", arm="raw", sample_key="t001", marker="m1")]
  total, = arm_totals.arm_totals(samples, segments, markers)
  assert (total["segments"], total["vadr_pass"], total["vadr_fail"]) == (
      2, 1, 1)
  assert (total["clade_called"], total["site_unreadable"]) == (0, 1)
  assert total["markers"] == 1


def test_marker_groups():
  states = cross_tabulate.marker_states([
      dict(pair="trimming", sample_id="s1", marker="HA cleavage",
           value_before="XXXX", value_after="RRKR", attention_changed="no",
           anchor_changed="yes"),
      dict(pair="trimming", sample_id="s2", marker="PB2 627",
           value_before="E", value_after="K", attention_changed="yes")],
      {"trimming": "trim"})
  assert states[("trim", "s1")]["readable"] == {"HA cleavage"}
  assert states[("trim", "s1")]["changed"] == set()
  assert states[("trim", "s2")]["changed"] == {"PB2 627"}
  rows = cross_tabulate.sample_rows(
      [dict(pair="trim", arm="raw", sample_key="t001", sample_id="s1",
            role=""),
       dict(pair="trim", arm="flucut", sample_key="t001", sample_id="s1",
            role="")],
      {"trim": "raw"}, {}, states, {("trim", "s1"): {"clade"}})
  assert len(rows) == 1
  assert rows[0]["any_call_changed"] == "yes"
  groups = cross_tabulate.summary(rows, cross_tabulate.MARKER_GROUPS)
  assert [g["samples"] for g in groups] == [0, 1, 0, 0]


def test_calls_a_classifier_does_not_apply_to():
  arms = [dict(pair="trim", sample_key="t001", sample_id="r", run="r",
               barcode="", role="", arm=a, irma="x") for a in ("raw", "flucut")]
  given = {("trim", "raw"): (set(), set()), ("trim", "flucut"): (set(), set())}
  rows = parse_calls.sample_calls(arms, {}, [], [], given)
  assert {r["clade"] for r in rows} == {"n/a"}
  assert {r["flumut_marker_list"] for r in rows} == {"n/a"}
  rows = [sample("t001", a, clade="n/a") for a in ("raw", "flucut")] + \
         [sample("t002", "raw"), sample("t002", "flucut", clade="x")]
  _, counts = compare_arms.compare(rows, [], PAIRS)
  clade = next(r for r in counts if r["call"] == "clade")
  assert (clade["samples"], clade["not_applicable"], clade["changed"]) == \
      (1, 1, 1)


def test_name_segments_of_influenza_b(tmp_path):
  irma = str(tmp_path / "irma")
  # segment 1 is PB1 in influenza B
  write_irma(irma, {"B_PB1": "ACGTACGT", "B_PB2": "TTTTACGAC",
                    "B_HA": "ACGTAC"},
             {1: "ACGTACGT", 2: "TTTTACGAC", 4: "ACGTAC"})
  named = consensus_fasta.name_segments(irma)
  assert [(r, s) for r, s, _ in named] == [
      ("B_PB1", "PB1"), ("B_PB2", "PB2"), ("B_HA", "HA")]
