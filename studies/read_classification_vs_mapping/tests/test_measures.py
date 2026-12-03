"""Tests of the scores, intervals and dataset handling of the
classification against mapping."""

import os
import sys

import numpy as np

sys.path.insert(0, os.path.join(os.path.dirname(__file__), "..", "scripts"))

import end_call_tables as ect  # noqa: E402
import end_calls  # noqa: E402
import sample_table  # noqa: E402
import summarise  # noqa: E402


def test_scores():
  s = ect.scores({"tp": 8, "fp_other_origin": 1, "fp_not_located": 1,
                  "fp_no_primer": 0, "fn": 2})
  assert np.isclose(s["precision"], 0.8)
  assert np.isclose(s["precision_primer_seen"], 8 / 9)
  assert np.isclose(s["recall"], 0.8)
  assert np.isclose(s["f1"], 0.8)


def test_wilson():
  low, high = ect.wilson(50, 100)
  assert low < 0.5 < high and np.isclose(low + high, 1.0)
  assert all(np.isnan(ect.wilson(0, 0)))


def test_build_of():
  assert sample_table.build_of(
      ".tools/flucut-21ed02a/bin/flucut -o out x.fastq") == "flucut-21ed02a"
  assert sample_table.build_of("/usr/bin/flucut x") == "/usr/bin/flucut"


def test_runs_and_subsets(tmp_path, monkeypatch):
  (tmp_path / "dataset.yaml").write_text("name: t\nsamples: samples.tsv\n")
  (tmp_path / "samples.tsv").write_text(
      "sample\trun\tsubset\n"
      "a/1\tr1\tfirst\nb/1\tr1\t\nc/2\t\tfirst\n")
  monkeypatch.setenv("DATASET", str(tmp_path / "dataset.yaml"))
  ect._RUNS.clear()
  assert ect.run_of("a/1") == "r1" and ect.run_of("b/1") == "r1"
  assert ect.run_of("c/2") == "c/2"      # no run: a run of its own
  assert summarise.subsets() == {"first": {"a/1", "c/2"}}


def test_ends_paired_by_their_place_in_the_read(tmp_path):
  """flucut took the read for the minus strand, the mapping for the plus
  strand: the start of the read is flucut's right end and the mapping's
  left end, and is counted as the 5' end with both calls."""
  import gzip
  import json
  from amplicon_classifier.table import HEADER
  cls = tmp_path / "classifier"
  cls.mkdir()
  (cls / "classifier_summary.json").write_text(json.dumps({
      "references": [{"name": "ref", "gene": "HA"}],
      "settings": {"terminal_window": 10}}))
  row = ("r\t1\t1\t900\tref\t+\t313\tUni12\t0\tinternal\t300\t587"
         "\tUni13\t0\tterminal\t0\t275\t.\tinternal_5p\t.\t0.99\t13"
         "\t288\t1\n")
  with gzip.open(cls / "reads.tsv.gz", "wt") as handle:
    handle.write(HEADER + row)
  reads = tmp_path / "flucut.fastq.gz"
  with gzip.open(reads, "wt") as handle:
    handle.write("@r\tfs:Z:-\tfr:Z:mbtuni-13\tor:Z:internal"
                 "\tmr:Z:ref:313:+\tct:Z:internal_3p\nACGT\n+\nIIII\n")
  out = tmp_path / "out"
  out.mkdir()
  end_calls.sample_tables(("s", str(cls), str(reads),
                           {"ref": (600, 12, 13)}, 60, str(out)))
  with gzip.open(out / "s.ends.tsv.gz", "rt") as handle:
    lines = [line.rstrip("\n").split("\t") for line in handle][1:]
  assert ["5'", "HA", "internal", "61", "internal", "61", "1"] in lines
  assert ["3'", "HA", "no primer", ".", "terminal", "0", "1"] in lines
