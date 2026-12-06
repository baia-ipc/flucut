"""Tests of the scores, intervals and dataset handling of the
classification against mapping."""

import os
import sys

import numpy as np
import pandas as pd
import pytest

sys.path.insert(0, os.path.join(os.path.dirname(__file__), "..", "scripts"))

import end_call_tables as ect  # noqa: E402
import end_calls  # noqa: E402
import internal_by_primer  # noqa: E402
import precision_recall  # noqa: E402
import sample_table  # noqa: E402
import summarise  # noqa: E402


def test_scores():
  s = ect.scores({"tp": 8, "fp": 2, "fp_primer_seen": 1, "fn": 2,
                  "tn": 88})
  assert np.isclose(s["precision"], 0.8)
  assert np.isclose(s["precision_primer_seen"], 8 / 9)
  assert np.isclose(s["recall"], 0.8)
  assert np.isclose(s["fpr"], 2 / 90)
  assert np.isclose(s["f1"], 0.8)


def _ends(rows):
  return pd.DataFrame(rows, columns=["end", "flucut", "mapping", "ends"])


ENDS = [("5'", "internal", "internal", 8),
        ("5'", "internal", "terminal", 2),
        ("5'", "terminal", "internal", 2),
        ("5'", "terminal", "terminal", 80),
        ("5'", "no primer", "no primer", 8),
        # excluded: never in a denominator, whatever flucut calls them
        ("5'", "internal", "undetermined", 500),
        ("5'", "terminal", "undetermined", 300),
        ("5'", "no primer", "undetermined", 200),
        # not paired: neither scored nor excluded
        ("5'", "internal", "split otherwise", 7)]


def test_undetermined_ends_never_enter_tpr_or_fpr():
  c = ect.class_counts(_ends(ENDS), "5'", "internal")
  assert c["tp"] + c["fp"] + c["fn"] + c["tn"] == 100
  assert (c["tp"], c["fp"], c["fn"], c["tn"]) == (8, 2, 2, 88)
  s = ect.scores(c)
  assert np.isclose(s["recall"], 0.8) and np.isclose(s["fpr"], 2 / 90)


def test_undetermined_ends_counted_as_excluded():
  e = ect.excluded_counts(_ends(ENDS), "5'")
  assert e["paired"] == 1100 and e["excluded"] == 1000
  assert np.isclose(e["excluded_share"], 1000 / 1100)
  assert (e["flucut_internal"], e["flucut_terminal"],
          e["flucut_no_primer"], e["flucut_not_located"]) == \
      (500, 300, 200, 0)


def test_confusion_matrix_has_the_excluded_column():
  # a row per call of flucut, a column per class of the mapping, which
  # has no not located
  table = _ends(ENDS)
  wide = precision_recall.confusion_matrix(table)
  classes = list(ect.COMPARED)
  assert "not located" not in classes
  assert list(wide.columns[2:2 + len(classes)]) == classes
  assert wide.columns[2 + len(classes)] == "undetermined"
  five = wide[wide.end == "5'"]
  assert list(five.flucut) == list(ect.FLUCUT_CALLS)
  assert int(five.undetermined.sum()) == 1000


def test_not_located_ends_of_flucut_are_a_share_not_a_class():
  rows = ENDS + [("5'", "not located", "terminal", 6),
                 ("5'", "not located", "internal", 4),
                 ("5'", "not located", "undetermined", 3)]
  n = ect.not_located_counts(_ends(rows), "5'")
  assert (n["classified"], n["not_located"]) == (110, 10)
  assert np.isclose(n["not_located_share"], 10 / 110)
  assert (n["mapping_terminal"], n["mapping_internal"],
          n["mapping_undetermined"]) == (6, 4, 3)
  # they count against the mapping's calls they fall in
  c = ect.class_counts(_ends(rows), "5'", "terminal")
  assert c["fn"] == 2 + 6


def test_wilson():
  low, high = ect.wilson(50, 100)
  assert low < 0.5 < high and np.isclose(low + high, 1.0)
  assert all(np.isnan(ect.wilson(0, 0)))


def test_build_of():
  assert sample_table.build_of(
      ".tools/flucut-21ed02a/bin/flucut -o out x.fastq") == "flucut-21ed02a"
  assert sample_table.build_of("/usr/bin/flucut x") == "/usr/bin/flucut"


def test_flucut_build_from_its_record(tmp_path):
  cmd = "/code/bin/flucut -o out x.fastq"
  assert sample_table.flucut_build(str(tmp_path), cmd) == "/code/bin/flucut"
  (tmp_path / "flucut_build.json").write_text('{"build": "flucut-1a2b3c4"}')
  assert sample_table.flucut_build(str(tmp_path), cmd) == "flucut-1a2b3c4"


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
      "references": [{"name": "ref", "gene": "HA"}]}))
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
  # with both primers, as flucut's tags
  assert ["5'", "HA", "internal", "61", "fr", "internal", "61", "fl",
          "1"] in lines
  assert ["3'", "HA", "no primer", ".", ".", "terminal", "0", "fr",
          "1"] in lines


def test_same_primer_of_the_ends_both_call_internal(monkeypatch):
  monkeypatch.setattr(precision_recall, "run_of", lambda sid: sid)
  stored = pd.DataFrame([("s", "3'", "internal", "internal", 10)],
                        columns=["sample_id", "end", "flucut", "mapping",
                                 "ends"])
  recomputed = pd.DataFrame(
      [("s", "3'", "internal", "internal", "fr", "fr", 6),
       ("s", "3'", "internal", "internal", "fr", "ff", 4),
       ("s", "3'", "terminal", "internal", "fr", "ff", 9)],
      columns=["sample_id", "end", "flucut", "mapping", "flucut_primer",
               "mapping_primer", "ends"])
  table = precision_recall.same_origin(stored, recomputed, {"s": "R10"})
  row = table[(table.stratum == "same primer, both internal")
              & (table.end == "3'")].iloc[0]
  assert (row.agree, row.called_by_both) == (6, 10)


def test_part_facing_an_amplicon_that_does_not_map_is_not_compared(
    tmp_path):
  """The mapping finds an amplicon and, joined to it, one that does not
  map (parts 1,x); flucut writes two parts. The first is compared with
  the amplicon, the second is split otherwise, as in the mapping
  check."""
  import gzip
  import json
  from amplicon_classifier.table import HEADER
  cls = tmp_path / "classifier"
  cls.mkdir()
  (cls / "classifier_summary.json").write_text(json.dumps({
      "references": [{"name": "ref", "gene": "HA"}]}))
  row = ("r\t1\t1\t900\tref\t+\t0\tUni12\t0\tterminal\t0\t587"
         "\tUni13\t0\tterminal\t0\t588\t.\tfull\t.\t0.99\t1"
         "\t588\t1,x\n")
  with gzip.open(cls / "reads.tsv.gz", "wt") as handle:
    handle.write(HEADER + row)
  reads = tmp_path / "flucut.fastq.gz"
  with gzip.open(reads, "wt") as handle:
    for k in (1, 2):
      handle.write(f"@r_{k}\tsp:Z:{k}/2\tfs:Z:+\tfl:Z:mbtuni-12"
                   "\tol:Z:terminal\tfr:Z:mbtuni-13\tor:Z:internal"
                   "\tct:Z:internal_3p\nACGT\n+\nIIII\n")
  out = tmp_path / "out"
  out.mkdir()
  end_calls.sample_tables(("s", str(cls), str(reads),
                           {"ref": (600, 12, 13)}, 60, str(out)))
  with gzip.open(out / "s.ends.tsv.gz", "rt") as handle:
    lines = [line.rstrip("\n").split("\t") for line in handle][1:]
  mapping = {(line[0], line[5]): int(line[8]) for line in lines}
  assert mapping[("3'", "terminal")] == 1
  assert mapping[("3'", "split otherwise")] == 1
  assert mapping[("5'", "split otherwise")] == 1


def test_internal_calls_by_flucut_primer_sum_to_the_total(monkeypatch):
  monkeypatch.setattr(internal_by_primer, "run_of", lambda sid: sid)
  ends = pd.DataFrame(
      [("s", "3'", "internal", "fr", "internal", "fr", 6),
       ("s", "3'", "internal", "ff", "internal", "ff", 3),
       # false calls where the mapping finds no primer still count
       ("s", "3'", "internal", "fr", "no primer", ".", 5),
       ("s", "3'", "internal", "fl", "terminal", "fr", 2),
       # a missed call: under the mapping's primer
       ("s", "3'", "terminal", "fr", "internal", "ff", 4),
       ("s", "3'", "internal", "fr", "undetermined", ".", 50),
       ("s", "3'", "terminal", "fr", "terminal", "fr", 90)],
      columns=["sample_id", "end", "flucut", "flucut_primer", "mapping",
               "mapping_primer", "ends"])
  table = internal_by_primer.primer_table(
      internal_by_primer.internal_counts(ends))
  t = table[table.end == "3'"].set_index("primer")
  assert (t.loc["Uni13", "tp"], t.loc["Uni13", "fp"],
          t.loc["Uni13", "fn"]) == (6, 5, 0)
  assert (t.loc["Uni12", "tp"], t.loc["Uni12", "fp"],
          t.loc["Uni12", "fn"]) == (3, 2, 4)
  assert t.loc["Uni12", "fp_primer_seen"] == 2
  assert (t.loc["all", "tp"], t.loc["all", "fp"],
          t.loc["all", "fn"]) == (9, 7, 4)
  stored = pd.DataFrame({"tp": [0, 9], "fp": [0, 7],
                         "fp_primer_seen": [0, 2], "fn": [0, 4]},
                        index=["5'", "3'"])
  internal_by_primer.check_sums(table, stored)
  stored.loc["3'", "fp"] = 8
  with pytest.raises(SystemExit):
    internal_by_primer.check_sums(table, stored)
