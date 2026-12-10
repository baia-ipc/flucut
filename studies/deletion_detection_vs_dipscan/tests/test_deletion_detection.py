"""Tests of the pieces of the comparison with DIPScan."""

import os
import sys

import pandas as pd
import pysam

sys.path.insert(0, os.path.join(os.path.dirname(__file__), "..", "scripts"))

import dipscan_outputs  # noqa: E402
import flucut_outputs  # noqa: E402
import label_references  # noqa: E402
import latex_table  # noqa: E402
import reads  # noqa: E402
from group_counts import counts  # noqa: E402
from truth import Deletion  # noqa: E402


def test_deletion_matches_within_tolerance():
  d = Deletion("H3N2_seg3_PA", 1929, 2124, 196, 8, "reference")
  assert d.matches("H3N2_seg3_PA", "1940-2110")
  assert not d.matches("H3N2_seg3_PA", "1900-2124")
  assert not d.matches("H3N2_seg1_PB2", "1929-2124")
  assert not d.matches("H3N2_seg3_PA", "")


def test_junction_of_one_skipped_region():
  header = pysam.AlignmentHeader.from_dict(
    {"SQ": [{"SN": "PA", "LN": 2300}]})
  read = pysam.AlignedSegment(header)
  read.reference_id = 0
  read.reference_start = 99
  read.cigarstring = "50M200N50M"
  read.query_sequence = "A" * 100
  assert dipscan_outputs.junction_of(read) == "150-349"
  read.cigarstring = "30M10N20M200N50M"
  assert dipscan_outputs.junction_of(read) is None


def test_original_name_of_split_reads():
  known = {"r1"}
  assert flucut_outputs.original_name("r1", known) == "r1"
  assert flucut_outputs.original_name("r2_1", known) == "r2"
  assert flucut_outputs.original_name("r3_j2", known) == "r3"


def test_label_by_type_numbering():
  assert label_references.label("H1N1_seg1_PB2") == "H1N1_seg1_PB2 segment 1"
  assert label_references.label("B_Austria_1359417_2021_seg1_PB2") == \
      "B_Austria_1359417_2021_seg1_PB2 Influenza B virus segment 2"


def test_terminus_counts(tmp_path):
  path = tmp_path / "r.fastq"
  path.write_text("@a\nNNAGCAAAAGCAGGTT\n+\nIIIIIIIIIIIIIIII\n"
                  "@b\nTTTTTTTTTTTTTTTTTTTTTTTTTTTTAGTAGAAACAAGG\n+\n"
                  + "I" * 41 + "\n")
  c = reads.describe(str(path), start_window=25)
  assert c["reads"] == 2 and c["max_length"] == 41
  assert c["uni12_at_start"] == 1 and c["uni13_anywhere"] == 1
  assert c["uni13_at_start"] == 0


def group(rows):
  columns = ["delvg_read_share", "dipscan_detected", "dipscan_other_selected",
             "flucut_deletion_reads_at_junction", "dipscan_junction_reads",
             "flucut_deletion_reads_elsewhere", "dipscan_delvg_share",
             "dipscan_start_error", "dipscan_end_error",
             "flucut_gap_start_error", "flucut_gap_end_error",
             "flucut_reads_with_primer_share", "flucut_internal_share"]
  return pd.DataFrame(rows, columns=columns)


def test_counts_over_samples():
  g = group([[0.5, "yes", "", 120, 150, 2, 0.48, 1, -2, 5, -11, 0.01, 0.01],
             [0.5, "no", "PB2:1-500", 8, 60, 0, "", "", "", "", "", 0.02,
              0.0]])
  c = counts(g)
  assert c["samples"] == 2 and c["dipscan_detected"] == 1
  assert c["dipscan_other_selected"] == 1
  assert c["flucut_10_or_more_reads"] == 1
  assert c["flucut_1_or_more_reads"] == 2
  assert c["dipscan_position_error_max"] == 2
  assert c["flucut_gap_error_max"] == 11
  assert c["dipscan_delvg_share_error_median"] == 0.02


def test_caption_from_the_tables():
  f = {"pairs": [50000, 500000], "genomes": 11, "mixtures": 10,
       "shortest": 196, "longest": 1704}
  text = latex_table.caption(f, "the data", "the truth")
  assert "at 50,000 and at 500,000 read pairs" in text
  assert "the eleven genomes of the truth" in text
  assert "deletions of 196 to 1,704 bases" in text
  assert latex_table.word(25) == "25"


def test_outputs_of_flucut_with_either_spelling_of_the_5p_terminal_name(
        tmp_path):
  import gzip
  (tmp_path / "summary.tsv").write_text(
    "output\tout_full\tout_deletion\nx\t7\t2\n")
  table = flucut_outputs.summary_table(str(tmp_path))
  assert table.loc[0, "out_terminal_5p"] == 7
  assert table.loc[0, "out_deletion"] == 2
  for spelling in ("full", "terminal_5p"):
    folder = tmp_path / spelling
    folder.mkdir()
    with gzip.open(folder / f"g.{spelling}.fastq.gz", "wt") as handle:
      handle.write("@r1\tfl:Z:x\nACGT\n+\nIIII\n")
    found = list(flucut_outputs.read_classes(str(folder), "g"))
    assert found == [("r1", "full", 1)]
