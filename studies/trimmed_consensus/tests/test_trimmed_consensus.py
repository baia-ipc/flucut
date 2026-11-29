"""Tests of the consensus comparison and of the deletion-free reads."""

import gzip
import os
import sys

sys.path.insert(0, os.path.join(os.path.dirname(__file__), "..", "scripts"))

import compare_consensus as cc  # noqa: E402
import drop_deletion_pairs as dd  # noqa: E402


def test_end_bases_and_a_substitution():
  ends, diffs = cc.compare_arms("ATGAAACCCGGGTAA", "ATGAAACCAGGGT")
  assert ends["end_only_first"] == 2 and ends["start_only_second"] == 0
  assert diffs == [(9, "C", "A", "substitution")]


def test_pairs_of_a_deletion_read_left_out(tmp_path):
  def write(path, records):
    with gzip.open(path, "wt") as f:
      for title in records:
        f.write(f"@{title}\nACGT\n+\nIIII\n")
  r1, r2 = tmp_path / "a_1.fastq.gz", tmp_path / "a_2.fastq.gz"
  write(r1, ["r1\tct:Z:fragment", "r2_j1\tct:Z:deletion", "r2_j2\tct:Z:x"])
  write(r2, ["r1\tct:Z:fragment", "r2\tct:Z:fragment"])
  dd.main(str(r1), str(r2), str(tmp_path / "out"))
  with gzip.open(tmp_path / "out_2.fastq.gz", "rt") as f:
    assert f.read().count("@") == 1
  assert dd.key("@r2_j1\tct:Z:deletion") == "r2"


def test_tables_of_two_sets(tmp_path):
  for s, seq in (("raw", "ATGAAACCCGGGTAA"), ("trimmed", "ATGAAACCAGGGTAA"),
                 ("no_deletions", "ATGAAACCAGGGTAA")):
    (tmp_path / "c" / "x" / s).mkdir(parents=True)
    (tmp_path / "c" / "x" / s / "B_HA.fasta").write_text(f">HA\n{seq}\n")
  cc.main(str(tmp_path / "c"), str(tmp_path), ["x"])
  rows = (tmp_path / "consensus_segments.tsv").read_text().splitlines()
  assert [r.split("\t")[-1] for r in rows[1:]] == ["1", "0"]
  diff = (tmp_path / "consensus_differences.tsv").read_text().splitlines()
  assert diff[1].split("\t")[4:] == ["9", "C", "A", "substitution",
                                     "1-15", "3", "CCC", "CCA", "P", "P"]
