"""Test of the table of deletion shares beside the labels."""

import csv
import os
import sys

sys.path.insert(0, os.path.join(os.path.dirname(__file__), "..", "scripts"))

import share_against_labels  # noqa: E402


def write(path, rows):
  with open(path, "w") as f:
    csv.writer(f, delimiter="\t", lineterminator="\n").writerows(rows)


def test_shares_beside_labels(tmp_path):
  write(tmp_path / "samples.tsv", [["sample", "label"], ["R1", "S1"]])
  write(tmp_path / "labels.tsv", [
    ["sample", "segment", "manual_defective", "dipscan_breakpoints",
     "dipscan_delvg_share", "dipscan_deletions"],
    ["S1", "PB1", "1", "2", "0.85", "100-900"]])
  write(tmp_path / "flucut_segments.tsv", [
    ["run", "file", "segment", "gene", "reference", "state", "mean_depth",
     "covered", "internal_share", "deletion_share"],
    ["R1", "R1_1", "1", "PB1", "x", "complete", "500", "1", "0", "0.176"],
    ["R1", "R1_2", "1", "PB1", "x", "complete", "480", "1", "0", "0.170"],
    ["R1", "R1_1", "7", "M", "y", "complete", "900", "1", "0", "0.001"]])
  share_against_labels.main(str(tmp_path / "samples.tsv"),
                      str(tmp_path / "labels.tsv"), str(tmp_path))
  out = list(csv.DictReader(open(tmp_path / "deletion_reads.tsv"),
                            delimiter="\t"))
  assert [r["gene"] for r in out] == ["M", "PB1"]
  assert out[0]["curators_flag"] == "NA"
  assert out[0]["flucut_deletion_share_r2"] == "NA"
  assert out[1]["flucut_deletion_share_r2"] == "0.170"
  assert out[1]["dipscan_delvg_share"] == "0.85"
