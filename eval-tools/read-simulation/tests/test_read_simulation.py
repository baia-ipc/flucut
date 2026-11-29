"""Tests of the simulator and the scorers."""

import gzip
import itertools
import os
import subprocess
import sys

from Bio.Seq import reverse_complement

from conftest import COMMAND
from read_simulation.fasta import read_fasta, segment_number


def run(*args):
  command = [sys.executable, "-I", COMMAND] + [str(a) for a in args]
  return subprocess.run(command, check=True, capture_output=True,
                        text=True).stdout


def simulate(genome, outdir, *options):
  run("simulate", genome, outdir, "--reads-per-segment", 50, "--seed", 3,
      *options)


def test_read_fasta(tmp_path):
  path = tmp_path / "a.fasta"
  path.write_text(">x1 flu segment 4\nacg\nTT\n>x2\nGG\n")
  assert read_fasta(path) == [("x1", "ACGTT", "x1 flu segment 4"),
                              ("x2", "GG", "x2")]
  assert segment_number("x1 flu segment 4") == 4
  assert segment_number("x2") is None


def test_reverse_complement_of_the_bases_used():
  """Biopython complements A, C, G, T, R and N as the simulator needs."""
  table = str.maketrans("ACGTRN", "TGCAYN")
  for n in range(1, 5):
    for seq in map("".join, itertools.product("ACGTRN", repeat=n)):
      assert reverse_complement(seq) == seq.translate(table)[::-1]


def test_simulation_is_reproducible(genome, tmp_path):
  simulate(genome, tmp_path / "a")
  simulate(genome, tmp_path / "b")
  for name in ("reads.fastq.gz", "truth.tsv.gz"):
    with gzip.open(tmp_path / "a" / name) as a, \
         gzip.open(tmp_path / "b" / name) as b:
      assert a.read() == b.read()


def test_unchanged_reads_lose_nothing(genome, tmp_path):
  simulate(genome, tmp_path / "sim")
  out = run("score-reads", tmp_path / "sim",
            tmp_path / "sim" / "reads.fastq.gz", "same")
  head, values = [l.split("\t") for l in out.strip().split("\n")]
  row = dict(zip(head, values))
  assert row["reads_in"] == row["reads_out"] == "150"
  assert row["reads_lost"] == row["template_removed"] == "0"
  assert row["not_found"] == "0"


def test_a_true_consensus_has_no_errors(genome, tmp_path):
  simulate(genome, tmp_path / "sim", "--internal-share", 0.3)
  irma = tmp_path / "irma" / "amended_consensus"
  os.makedirs(irma)
  for name, seq, header in read_fasta(genome):
    n = segment_number(header)
    (irma / ("s_%d.fa" % n)).write_text(">c\n%s\n" % seq)
  out = run("score-consensus", tmp_path / "sim", tmp_path / "irma", "t")
  head, *lines = [l.split("\t") for l in out.strip().split("\n")]
  assert len(lines) == 3
  for values in lines:
    row = dict(zip(head, values))
    assert [row[c] for c in ("subst", "ins", "del", "ambiguous")] == ["0"] * 4
