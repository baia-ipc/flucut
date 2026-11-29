"""Tests of the reading of flucut's output and of the tables of the
subtype reads."""

import os
import sys

sys.path.insert(0, os.path.join(os.path.dirname(__file__), "..", "scripts"))

import agreement_tables  # noqa: E402
import collect  # noqa: E402
import flucut_output  # noqa: E402
import reference_distance  # noqa: E402
import simulated_samples  # noqa: E402
import tables_io  # noqa: E402
import threshold_scan  # noqa: E402
import truth_tables  # noqa: E402

ENTRY = {"leading": "H5", "second": "H9", "reads": 200, "leading_reads": 180,
         "second_reads": 12, "second_expected": 1.5, "second_excess": 10.5,
         "second_share": 0.0525, "above_threshold": True,
         "scattered_reads": 8, "scattered_share": 0.04,
         "distant_reference": False}


def test_subtype_rows():
  summary = {"all": {"reads": {"in": 5000},
                     "sample": {"subtype": "H5N1",
                                "subtype_reads": {"ha": ENTRY,
                                                  "na": None}}}}
  ha, na = flucut_output.subtype_rows(summary)
  assert ha[:3] == ["5000", "H5N1", "HA"]
  values = dict(zip(flucut_output.SUBTYPE_COLUMNS, ha[3:]))
  assert values["leading_share"] == "0.9000"
  assert values["above_threshold"] == "1"
  assert values["distant_reference"] == "0"
  assert values["second_excess"] == "10.5"
  assert na[2] == "NA" and set(na[3:]) == {""}


def test_build_without_scattered_reads():
  entry = {k: v for k, v in ENTRY.items() if not k.startswith(
      ("scattered", "distant"))}
  entry["second"] = None
  summary = {"groups": [{"reads": {"in": 10},
                         "sample": {"subtype": None,
                                    "subtype_reads": {"ha": entry}}}]}
  ha, _ = flucut_output.subtype_rows(summary)
  values = dict(zip(flucut_output.SUBTYPE_COLUMNS, ha[3:]))
  assert ha[1] == "none" and values["second"] == "none"
  assert values["scattered_share"] == "" and values["distant_reference"] == ""


MESSAGES = """\
# x | DEBUG | votes of segment 4 (HA) for r.fq: ref1 30
# x | DEBUG | votes of segment 4 (HA) for r.fq: ref2 10
# x | INFO | probes within a read of segment 4 (HA) for r.fq: 12 reads \
with several voting probes, all for one reference in 9 (75.0%; 60.0% \
expected if the probes voted independently of their read); by reference, \
with the reads expected: ref1 8 (6.2), ref2 1 (0.4)
# x | INFO | 136 reference sequences read from /x/refs.fasta
"""


def test_agreement_rows():
  rows = flucut_output.agreement_rows(MESSAGES, {"ref1": "H5N1"})
  assert rows == [["4", "12", "ref1", "H5N1", "30", "40", "8", "6.2"],
                  ["4", "12", "ref2", "unknown", "10", "40", "1", "0.4"]]
  assert flucut_output.references_used(MESSAGES) == "/x/refs.fasta"


def test_simulation_design():
  row = {"genome": "a", "minor_genome": "b", "minor_share": "0.05",
         "reads_per_segment": "400", "na_reads": "40"}
  assert simulated_samples.strain_reads(row) == (380, 20)
  assert simulated_samples.segment_reads(row, 380) == "6:38"
  assert simulated_samples.segment_reads(row, 20) == "6:2"
  single = dict(row, minor_genome="", na_reads="")
  assert simulated_samples.strain_reads(single) == (400, 0)
  assert simulated_samples.segment_reads(single, 400) == ""
  assert not simulated_samples.is_simulated({"reads_1": "x"})


def test_expected_second():
  subtypes = {"a": "H5N1", "b": "H9N2", "c": "H5N8"}
  row = {"genome": "a", "minor_genome": "b"}
  assert collect.expected_second(row, "HA", subtypes) == "H9"
  assert collect.expected_second(row, "NA", subtypes) == "N2"
  row = {"genome": "a", "minor_genome": "c"}
  assert collect.expected_second(row, "HA", subtypes) == "none"
  assert collect.expected_second(row, "NA", subtypes) == "N8"
  assert collect.expected_second({"genome": "a", "minor_genome": ""},
                                 "HA", subtypes) == "none"
  assert collect.expected_second({"reads_1": "x"}, "HA", subtypes) == ""


def subtype_row(sample, expected, share, second, excess, reads, above):
  return {"sample": sample, "series": "s", "gene": "HA",
          "genome": "a", "minor_genome": "b" if share != "0" else "",
          "minor_share": share, "expected_second": expected,
          "leading": "H5", "second": second, "reads": str(reads),
          "second_reads": "3", "second_excess": str(excess),
          "above_threshold": above}


def test_truth_tables_and_scan():
  rows = [subtype_row("x1", "none", "0", "none", 0.0, 100, "0"),
          subtype_row("x2", "H9", "0.05", "H9", 4.0, 100, "1"),
          subtype_row("x3", "H9", "0.05", "H3", 4.0, 100, "1"),
          subtype_row("x4", "H9", "0.01", "H9", 1.0, 100, "0")]
  _, out = truth_tables.one_subtype(rows)
  assert out == [["s", "HA", 1, 100, 0, 3, "0.0"]]
  _, out = truth_tables.remarked(rows, False)
  assert out == [["s", "5%", "1/2", "-"], ["s", "1%", "0/1", "-"]]
  header, out = threshold_scan.scan(rows, [0.5, 2.5], [0, 0.05])
  assert header[-2:] == ["minor_5%", "minor_1%"]
  assert out[0][3:] == [0.5, 0, "0/1", "1/2", "1/1"]
  assert out[-1][3:] == [2.5, 0.05, "0/1", "0/2", "0/1"]


def test_agreement_statistic(tmp_path):
  tables_io.write(str(tmp_path / "samples.tsv"),
                  ["sample", "series", "genome", "minor_genome",
                   "minor_share"],
                  [["one", "s", "a", "", "0"], ["mix", "s", "a", "b", "0.1"]])
  agreement = []
  for sample, other in (("one", "2"), ("mix", "9")):
    agreement += [[sample, "4", "20", "r1", "H5N1", "50", "60", "15", "14.0"],
                  [sample, "4", "20", "r2", "H9N2", "10", "60", other, "1.0"]]
  tables_io.write(str(tmp_path / "read_agreement.tsv"),
                  ["sample", "segment", "reads", "reference", "subtype",
                   "votes", "segment_votes", "agreeing", "expected"],
                  agreement)
  stats = agreement_tables.load(str(tmp_path))
  _, single = agreement_tables.single(stats)
  assert single == [["s", "HA", 1, 20, 2, "1.0"]]
  _, detected = agreement_tables.detected(stats)
  assert detected[0][:4] == ["s", "a", "b", "10%"] and detected[0][7] == "1/1"
  _, lowest = agreement_tables.lowest(stats)
  assert lowest[0][6] == "10%" and lowest[0][3] == "-"


def test_reference_distance_bands():
  assert reference_distance.band_name(float("-inf"), 0.8) == "<0.8"
  assert reference_distance.band_name(0.9, float("inf")) == ">=0.9"
  rows = [{"gene": "NA", "identity": 0.77, "scattered_share": 0.72,
           "distant_reference": "1"},
          {"gene": "NA", "identity": 0.97, "scattered_share": 0.02,
           "distant_reference": "0"}]
  _, out = reference_distance.by_identity(rows, [0.9])
  assert out[2] == ["NA", "<0.9", 1, "0.7200", "0.7200", 1]
  assert out[3] == ["NA", ">=0.9", 1, "0.0200", "0.0200", 0]
  _, out = reference_distance.by_share(rows, [0.5])
  assert out[3] == ["NA", ">=0.5", 1, "0.7700", "0.7700"]
