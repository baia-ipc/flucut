"""Tests of simulate-illumina: where a read pair is read from, and (if
ReSeq and a profile are there) a small run."""

import collections
import gzip
import os
import shutil
import subprocess
import sys

import pytest

from conftest import COMMAND, run
from read_simulation import illumina_pairs as pairs
from read_simulation.amplicon import Amplicon
from read_simulation.illumina_amplicons import Contig

HERE = os.path.dirname(os.path.abspath(__file__))
# the profile made from the run SRR9678394 (references/simulated_illumina
# of the data tree), or the one in READ_SIMULATION_RESEQ_PROFILE
PROFILE = os.environ.get("READ_SIMULATION_RESEQ_PROFILE") or os.path.join(
    HERE, "..", "..", "..", "..", "references", "simulated_illumina",
    "SRR9678394.reseq")
needs_reseq = pytest.mark.skipif(
    shutil.which("reseq") is None or not os.path.exists(PROFILE),
    reason="reseq or its profile is not there")


def test_parse_header():
  header = "@ReseqRead1_1:4:a00001:80:0:1337:1337 77M E0"
  assert pairs.parse_header(header) == (4, "a00001", 80, "77M")


def test_ref_span_follows_the_cigar():
  assert pairs.ref_span("50M2D50M", 100, False) == 102
  assert pairs.ref_span("50M2I48M", 100, False) == 98
  assert pairs.ref_span("50M2D50M", 40, False) == 40
  # a reverse read starts at the end of the CIGAR
  assert pairs.ref_span("30M2D70M", 50, True) == 50
  assert pairs.ref_span("30M2D70M", 100, True) == 102
  # clipped bases (the adapter) are not on the amplicon
  assert pairs.ref_span("83M66S2H", 151, False) == 83
  assert pairs.clipped_bases("83M66S2H", 151, False) == 68
  assert pairs.clipped_bases("83M66S2H", 100, False) == 17


def test_read_interval():
  assert pairs.read_interval(11, False, "100M", 100) == (10, 110)
  assert pairs.read_interval(207, True, "100M", 100) == (107, 207)
  # cut to 60 bases from the 5' end
  assert pairs.read_interval(207, True, "100M", 60) == (147, 207)


def test_which_primers():
  assert pairs.which_primers(12, 0) == "left"
  assert pairs.which_primers(0, 6) == "right"
  assert pairs.which_primers(5, 5) == "none"
  assert pairs.which_primers(7, 9) == "both"


LABELS = "ttppppppppppTTTTTTTTTTTTTTTTTTTTppppppptt"


def contig(kind="full"):
  amp = Amplicon("A" * len(LABELS), LABELS, kind, "terminal_5p", [])
  return Contig("a1", "seg", amp, None, 1000)


def test_covered_bases_of_the_ends():
  # one read over the left primer and some template, one over the right
  assert pairs.covered_bases(LABELS, [(0, 20), (30, 41)]) == (10, 2, 7, 2)
  assert pairs.covered_bases(LABELS, [(15, 25)]) == (0, 0, 0, 0)
  assert pairs.covered_bases("TTT", [(0, 3)]) == (0, 0, 0, 0)


def test_pair_row():
  rec1 = ("@ReseqRead1_1:1:a1:41:0:1337:1337 41M E0", "A" * 41, "I" * 41)
  rec2 = ("@ReseqRead1_1:1:a1:41:0:1337:1337 41M E0", "A" * 41, "I" * 41)
  row = pairs.pair_row("p1", contig(), rec1, rec2, 41, 41)
  fields = dict(zip(pairs.PAIR_COLUMNS, row))
  assert (fields["start"], fields["end"], fields["strand1"]) == (0, 41, "+")
  assert fields["contains"] == "both"
  assert (fields["left_primer"], fields["right_primer"]) == (10, 7)
  # a primer dimer contains no primer
  row = pairs.pair_row("p1", contig("dimer"), rec1, rec2, 41, 41)
  assert dict(zip(pairs.PAIR_COLUMNS, row))["contains"] == "none"


def table(path):
  with gzip.open(path, "rt") as f:
    head = f.readline().rstrip("\n").split("\t")
    return [dict(zip(head, line.rstrip("\n").split("\t"))) for line in f]


def fastq_sequences(path):
  with gzip.open(path, "rt") as f:
    return [line.rstrip("\n") for n, line in enumerate(f) if n % 4 == 1]


def read_amplicons(path):
  amplicons, name = {}, None
  for line in open(path):
    if line[0] == ">":
      name = line[1:].strip()
      amplicons[name] = ""
    else:
      amplicons[name] += line.strip()
  return amplicons


@needs_reseq
def test_simulate_illumina(genome, tmp_path):
  out = tmp_path / "sim"
  run("simulate-illumina", genome, out, "--profile", PROFILE, "--pairs", 400,
      "--amplicons-per-segment", 3, "--read-length", 100, "--seed", 2)
  rows = table(out / "pairs.tsv.gz")
  r1 = fastq_sequences(out / "reads_1.fastq.gz")
  r2 = fastq_sequences(out / "reads_2.fastq.gz")
  assert len(rows) == len(r1) == len(r2) == 400
  assert max(map(len, r1 + r2)) == 100
  ends = table(out / "ends.tsv.gz")
  assert len(ends) == 2 * len(read_amplicons(out / "amplicons.fasta"))
  # each read is the amplicon at its interval, up to sequencing errors
  amplicons = read_amplicons(out / "amplicons.fasta")
  labels = {r["amplicon"]: r["labels"]
            for r in table(out / "amplicons.tsv.gz")}
  comp = str.maketrans("ACGTN", "TGCAN")
  checked = collections.Counter()
  for row, seq1, seq2 in zip(rows, r1, r2):
    assert len(labels[row["amplicon"]]) == len(amplicons[row["amplicon"]])
    for seq, start, end, plus in (
        (seq1, row["start1"], row["end1"], row["strand1"] == "+"),
        (seq2, row["start2"], row["end2"], row["strand1"] != "+")):
      ref = amplicons[row["amplicon"]][int(start):int(end)]
      seq = seq if plus else seq.translate(comp)[::-1]
      if len(ref) == len(seq):
        wrong = sum(a != b for a, b in zip(ref, seq))
        checked["close" if wrong <= len(seq) // 5 else "far"] += 1
  assert checked["close"] > 0.9 * sum(checked.values())
  assert set(r["contains"] for r in rows) <= {"left", "right", "both", "none"}


@needs_reseq
def test_read_length_longer_than_the_profile_is_refused(genome, tmp_path):
  command = [sys.executable, "-I", COMMAND, "simulate-illumina", str(genome),
             str(tmp_path / "sim"), "--profile", PROFILE, "--pairs", 100,
             "--amplicons-per-segment", 2, "--read-length", 400]
  done = subprocess.run([str(c) for c in command], capture_output=True,
                        text=True)
  assert done.returncode != 0
  assert "at most" in done.stderr
