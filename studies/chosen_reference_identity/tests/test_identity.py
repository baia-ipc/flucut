"""Tests of the identity of the chosen and the closest reference."""

import os
import sys

sys.path.insert(0, os.path.join(os.path.dirname(__file__), "..", "scripts"))

import identity  # noqa: E402

SEG = "AGCAGAAGCGTTACCGGATTACCAGGTTCAAGTCGA"


def write(path, text):
  with open(path, "w") as f:
    f.write(text)
  return str(path)


def summary(tmp_path, chosen):
  refs = write(tmp_path / "refs.fasta",
               ">r1 x\n" + SEG + "\n"                       # identical
               ">r2 x\n" + SEG[:10] + "C" + SEG[11:] + "\n"  # one edit
               ">r3 x\n" + SEG + "\n")                      # another gene
  return {
      "references": {"file": refs, "sequences": [
          {"name": "r1", "virus": "B", "gene": "MP"},
          {"name": "r2", "virus": "B", "gene": "M"},
          {"name": "r3", "virus": "B", "gene": "NS"}]},
      "groups": [{"sample": {"segments": [
          {"gene": "M", "reference": chosen}]}}],
  }


def test_closest_and_chosen(tmp_path):
  genome = write(tmp_path / "genome.fasta",
                 ">acc1 Influenza B virus segment 7\n" + SEG + "\n")
  rows = identity.sample_rows("s", genome, summary(tmp_path, "r2"), "B",
                              {})
  assert len(rows) == 1
  row = dict(zip(identity.COLUMNS, rows[0]))
  assert row["gene"] == "M" and row["segment"] == "7"
  assert row["closest_reference"] == "r1"
  assert row["closest_identity"] == "1.0000"
  assert row["chosen_reference"] == "r2"
  assert row["chosen_identity"] == "%.4f" % (1 - 1 / len(SEG))
  assert row["chosen_is_closest"] == "no"


def test_no_choice(tmp_path):
  genome = write(tmp_path / "genome.fasta",
                 ">acc1 Influenza B virus segment 7\n" + SEG + "\n")
  s = summary(tmp_path, "r1")
  s["groups"] = []
  row = dict(zip(identity.COLUMNS,
                 identity.sample_rows("s", genome, s, "B", {})[0]))
  assert row["chosen_reference"] == "NA"
  assert row["chosen_is_closest"] == "NA"
