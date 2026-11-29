"""Tests of the reading of flucut's anchor report and of the records
without the fusion peptide."""

import os
import sys

sys.path.insert(0, os.path.join(os.path.dirname(__file__), "..",
                                "scripts"))

import anchor_misses  # noqa: E402
import anchor_scan  # noqa: E402

LOG = """\
2026-01-01 | DEBUG | The fusion peptide occurs 2 times in the HA \
reference AB000001.1: the first is taken
2026-01-01 | DEBUG | The cleavage site is not read from the HA \
reference AB000002.1: the fusion peptide is not in it
2026-01-01 | DEBUG | The bases of the fusion peptide anchor are found \
elsewhere in the HA reference AB000003.1 as well
2026-01-01 | DEBUG | Cleavage site anchors built (3 HA references with \
the fusion peptide)
"""


def read(log):
  occurrences, no_site, elsewhere, with_peptide = {}, {}, set(), None
  for line in log.splitlines():
    found = anchor_scan.SEVERAL.search(line)
    if found:
      occurrences[found.group(2)] = int(found.group(1))
    found = anchor_scan.NO_SITE.search(line)
    if found:
      no_site[found.group(1)] = found.group(2)
    found = anchor_scan.ELSEWHERE.search(line)
    if found:
      elsewhere.add(found.group(1))
    found = anchor_scan.WITH_PEPTIDE.search(line)
    if found:
      with_peptide = int(found.group(1))
  return occurrences, no_site, elsewhere, with_peptide


def test_report_is_read():
  occurrences, no_site, elsewhere, with_peptide = read(LOG)
  assert occurrences == {"AB000001.1": 2}
  assert no_site == {"AB000002.1": "the fusion peptide is not in it"}
  assert elsewhere == {"AB000003.1"}
  assert with_peptide == 3


def test_summary_counts_the_records_flucut_said_nothing_about():
  occurrences, no_site, elsewhere, with_peptide = read(LOG)
  names = [f"AB00000{i}.1" for i in range(1, 6)]
  row = anchor_scan.summary_row("H5", names, occurrences, no_site,
                                elsewhere, with_peptide)
  assert row["records"] == 5 and row["anchor_built"] == 3
  assert row["anchor_several_times"] == 1 and row["anchor_once"] == 2
  assert row["no_site"] == 1 and row["no_fusion_peptide"] == 1
  assert row["bases_found_elsewhere"] == 1
  assert row["not_read_as_ha"] == 1


def test_lysine_from_aaa_is_told_from_another_spelling():
  window = "GLFGAKAG"
  differs = "6I>K:AAA"
  assert anchor_misses.reason(window, differs, 1) == \
      "lysine from AAA where the peptide has isoleucine"
  assert anchor_misses.reason(window, "6I>K:AAG", 1) == \
      "another spelling of the peptide"
  assert anchor_misses.reason("GLFGAXAG", "", 1) == \
      "ambiguity codes in the sequence"
  assert anchor_misses.reason("MNPQRSTV", "", 5) == \
      "no fusion peptide in the record"


def test_nearest_window_is_found_in_any_frame():
  codon = {"G": "GGT", "L": "CTT", "F": "TTT", "A": "GCT", "K": "AAA",
           "M": "ATG"}
  seq = "AA" + "".join(codon[c] for c in "MGLFGAKAGM")
  wrong, start, window, frame = anchor_misses.nearest(seq)
  assert window == "GLFGAKAG" and wrong == 1 and frame == 2
  assert anchor_misses.differences(window, seq, frame, start) == "6I>K:AAA"
