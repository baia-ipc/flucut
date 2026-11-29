"""The measures of junctions and the tables made from them."""

import subprocess
import sys

import numpy as np

from conftest import COMMAND
from deletion_reads.gap_classes import class_of
from deletion_reads.junctions import (matched_samples, microhomology,
                                      random_junctions)

HEADER = "sample\treference\tleft_to\tright_from\tshare\n"


def run(*args):
  return subprocess.run([sys.executable, "-I", COMMAND, *map(str, args)],
                        check=True, capture_output=True, text=True).stdout


def test_microhomology_counts_the_shared_stretch_only_in_acgt():
  assert microhomology("AAAACCCCCGGGG", 5, 9) == 0
  assert microhomology("GGGATCATCATCGGG", 4, 6) == 3
  # N never matches, and the value is at most the deletion length
  assert microhomology("NNNNNNNN", 3, 4) == 0
  assert microhomology("AAAAAAAAAA", 3, 4) == 2


def test_matched_samples_are_the_other_samples_with_both_breakpoints_near():
  L = np.array([100, 101, 500, 100])
  R = np.array([400, 402, 900, 400])
  S = np.array([0, 1, 2, 0])
  found = matched_samples(L, R, S, 2)
  assert [list(m) for m in found] == [[1], [0], [], [1]]


def test_random_junctions_keep_the_minimum_deletion():
  rng = np.random.default_rng(1)
  L = np.arange(100, 200)
  R = np.arange(300, 400)
  left, right = random_junctions(L, R, 50, 100, rng)
  assert len(left) == len(right) == 50
  assert (right - left - 1 >= 100).all()


def test_classes_of_the_gap():
  assert class_of(14) is None
  assert class_of(15) == "15-29" and class_of(250) == ">=250"


def test_recurrence_table(tmp_path):
  rows = ["a/1\trec\t100\t400\t0.1", "b/1\trec\t101\t401\t0.1",
          "c/1\trec\t700\t900\t0.1", "d/1\trec\t100\t400\t0.9"]
  table = tmp_path / "junctions.tsv"
  table.write_text(HEADER + "\n".join(rows) + "\n")
  out = run("recurrence", table, "--draws", 2).strip().split("\n")
  cells = {l.split("\t")[0]: l.split("\t") for l in out[1:]}
  # a and b recur in each other (d is dropped by the share filter)
  assert cells[">=250"][1:3] == ["2", "1.0000"]
  assert cells["100-249"][1:3] == ["1", "0.0000"]


def test_microhomology_table(tmp_path):
  seq = "ACGT" * 100
  fasta = tmp_path / "ref.fasta"
  fasta.write_text(">rec\n%s\n" % seq)
  table = tmp_path / "junctions.tsv"
  table.write_text(HEADER + "a/1\trec\t100\t140\t0.1\n")
  out = run("microhomology", table, fasta, "--draws", 1).strip().split("\n")
  assert out[0].startswith("gap\tjunctions")
  assert out[1].split("\t")[:2] == ["30-49", "0"] or \
      out[2].split("\t")[:2] == ["30-49", "1"]
