"""Tests of the tables of the reference set comparison, on tiny fixtures."""

import json
import os
import sys

sys.path.insert(0, os.path.join(os.path.dirname(__file__), "..", "scripts"))

import dataset_summary  # noqa: E402
import differences_table  # noqa: E402
import per_sample_table  # noqa: E402
import run_list  # noqa: E402
import summary_fields  # noqa: E402


def summary(virus="A", subtype="H5N1", found=8, complete=8, written=90,
            unknown=(3, 4), marker="K"):
  return {"references": {"sequences": [{"name": "r1"}, {"name": "r2"}]},
          "all": {
            "reads": {"in": 100, "written": written, "bases_in": 1000,
                      "bases_written": written * 10, "both_primers": 80,
                      "one_primer": 10, "no_primer": 0},
            "ends": {"left": {"terminal": 70, "internal": 5,
                              "unknown": unknown[0]},
                     "right": {"terminal": 70, "internal": 5,
                               "unknown": unknown[1]}},
            "internal_sites": [{"end": "left", "reference": "r1",
                                "position": 1089, "reads": 12}],
            "markers": [{"name": "PB2-627", "value": marker}],
            "sample": {"virus": virus, "subtype": subtype, "state": "complete",
                       "segments_expected": 8, "segments_found": found,
                       "segments_complete": complete, "flags": ["b", "a"],
                       "subtype_reads": {"ha": {"leading": "H5"},
                                         "na": {"leading": "N1"}}}}}


LOG = ("# 2026-12-07 18:20:57 | SUCCESS | Trimming x.fastq.gz...\n"
       "# 2026-12-07 18:21:01 | WARNING | out/reads.fastq.gz: HA segment: "
       "235 of 364 complete amplicons shorter\n")


def test_row():
  row = summary_fields.row(summary(), LOG)
  assert row["virus"] == "A" and row["ha_subtype"] == "H5"
  assert row["ends_unknown"] == 7
  assert row["flags"] == "a,b"
  assert row["internal_site_list"] == "left:r1:1089:12"
  assert row["warnings"] == 1
  assert row["messages"] == "WARNING: HA segment: 235 of 364 complete " \
      "amplicons shorter"
  assert row["reference_sequences"] == 2
  assert set(row) == set(summary_fields.COLUMNS)


def test_row_without_references():
  bare = {"references": None, "all": {"reads": {"in": 5, "written": 4},
                                      "sample": None, "ends": None,
                                      "internal_sites": [], "markers": []}}
  row = summary_fields.row(bare)
  assert row["subtype"] == "NA" and row["ends_unknown"] == "NA"
  assert row["reads_written"] == 4 and row["reference_sequences"] == 0
  assert summary_fields.virus(bare) == "-"


def make_runs(tmp_path, runs):
  """runs: {(set, sample): summary or None}"""
  for (name, sample), s in runs.items():
    path = tmp_path / name / (sample + ".log")
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(LOG)
    if s is not None:
      d = tmp_path / name / sample
      d.mkdir(parents=True, exist_ok=True)
      (d / "flucut_summary.json").write_text(json.dumps(s))


SETS = [("builtin", ["any"]), ("irma_panel", ["A"]), ("none", ["any"])]


def build(tmp_path):
  make_runs(tmp_path, {
    ("builtin", "s1"): summary(),
    ("irma_panel", "s1"): summary(subtype="H5N2", found=7, written=80,
                                  unknown=(10, 10), marker="R"),
    ("none", "s1"): {"references": None, "all": {
      "reads": {"in": 100, "written": 95}, "sample": None, "ends": None,
      "internal_sites": [], "markers": []}},
    ("builtin", "s2"): summary(virus="B", subtype="B/Victoria"),
    ("none", "s2"): summary(virus="B", subtype="B/Victoria"),
  })
  rows = []
  for s in ["s1", "s2"]:
    rows += per_sample_table.sample_rows("d", s, SETS, str(tmp_path))
  return per_sample_table.table(rows)


def test_per_sample_table(tmp_path):
  t = build(tmp_path)
  head = t[0]
  assert head[:4] == ["dataset", "sample", "reference_set", "status"]
  assert head[-1] == "marker_PB2-627"
  status = {(r[1], r[2]): r[3] for r in t[1:]}
  assert status[("s1", "irma_panel")] == "run"
  assert status[("s2", "irma_panel")] == "skipped_virus"
  assert status[("s2", "none")] == "run"
  assert all(len(r) == len(head) for r in t)
  by = {(r[1], r[2]): dict(zip(head, r)) for r in t[1:]}
  assert by[("s1", "none")]["marker_PB2-627"] == "-"
  assert by[("s2", "irma_panel")]["marker_PB2-627"] == "NA"


def test_differences_and_summary(tmp_path):
  t = build(tmp_path)
  rows = [dict(zip(t[0], r)) for r in t[1:]]
  d = differences_table.table(rows)
  head = d[0]
  by = {r[1]: dict(zip(head, r)) for r in d[1:]}
  s1, s2 = by["s1"], by["s2"]
  assert s1["irma_panel_compared"] == "yes"
  assert s1["irma_panel_subtype_changed"] == "yes"
  assert s1["irma_panel_segments_found_changed"] == "yes"
  assert s1["irma_panel_segments_complete_changed"] == "no"
  assert s1["irma_panel_reads_written_difference"] == "-10"
  assert s1["irma_panel_ends_unknown_difference"] == "13"
  assert s1["irma_panel_marker_changes"] == "1"
  assert s1["irma_panel_marker_changes_names"] == "PB2-627"
  assert s1["none_subtype"] == "NA" and s1["none_subtype_changed"] == "yes"
  assert s1["none_reads_written_difference"] == "5"
  assert s2["irma_panel_compared"] == "no"
  assert s2["irma_panel_subtype_changed"] == "NA"
  assert s2["none_marker_changes"] == "0"
  out = dataset_summary.summarise(head, d[1:])
  got = {(r[1], r[2]): r[3] for r in out[1:]}
  assert got[("builtin_vs_irma_panel", "compared")] == "1"
  assert got[("builtin_vs_irma_panel", "subtype")] == "1"
  assert got[("builtin_vs_irma_panel", "marker values")] == "1"
  assert got[("builtin_vs_none", "compared")] == "2"
  assert got[("builtin_vs_none", "subtype")] == "1"
  assert got[("builtin_vs_none", "any difference")] == "1"


def test_run_list():
  settings = {"platform_default": "nanopore",
              "platform_options": {"nanopore": "", "illumina": "-p illumina"}}
  rows = run_list.read_rows([
    "a\tr1.gz\t\t\t\n",
    "b\tr1.gz\tr2.gz\t\tillumina\n",
    "c\tr1.gz\t\t--chimeras keep\tnanopore\n",
    "d\tr1.gz\t\t-\tillumina\n"])
  out = run_list.run_list(rows, settings)
  assert out[0] == ["a", "r1.gz", "-", "-"]
  assert out[1] == ["b", "r1.gz", "r2.gz", "-p illumina"]
  assert out[2][3] == "--chimeras keep"
  assert out[3][3] == "-p illumina"
