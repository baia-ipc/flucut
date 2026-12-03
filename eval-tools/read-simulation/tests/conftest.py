"""The fixtures of the tests."""

import os
import random
import subprocess
import sys

import pytest

HERE = os.path.dirname(os.path.abspath(__file__))
PACKAGE = os.path.join(HERE, "..")
COMMAND = os.path.join(PACKAGE, "read-simulation")
sys.path.insert(0, PACKAGE)

UNI12 = "AGCAAAAGCAGG"
UNI13_RC = "CCTTGTTTCTACT"


def random_seq(n, seed):
  rng = random.Random(seed)
  return "".join(rng.choice("ACGT") for _ in range(n))


@pytest.fixture
def genome(tmp_path):
  """A genome of three segments (1, 4, 8) with the conserved termini."""
  path = tmp_path / "genome.fasta"
  with open(path, "w") as out:
    for segment, length in ((1, 2300), (4, 1750), (8, 880)):
      seq = UNI12 + random_seq(length - 25, segment) + UNI13_RC
      out.write(">seg%d test virus segment %d\n%s\n" % (segment, segment, seq))
  return path


def run(*args):
  """Run read-simulation with the arguments and return its output."""
  command = [sys.executable, "-I", COMMAND] + [str(a) for a in args]
  return subprocess.run(command, check=True, capture_output=True,
                        text=True).stdout
