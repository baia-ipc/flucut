"""Tests of the alignments, read classes and tags of the consensus
changes by trimming."""

import os
import sys

sys.path.insert(0, os.path.join(os.path.dirname(__file__), "..", "scripts"))

import change_counts  # noqa: E402
import consensus_differences as cd  # noqa: E402
import flucut_site_reads  # noqa: E402
import other_isolates  # noqa: E402
import site_primer_similarity as sps  # noqa: E402
import summary_by_position  # noqa: E402
import trimmed_runs as tr  # noqa: E402

PRIMER = {"uni12A": "AGCAAAAGCAGG", "uni12G": "AGCGAAAGCAGG"}


def test_differences():
  ref = "ATGAAACCCGGGTTT"
  assert cd.differences(ref, ref) == []
  assert cd.differences("ATGAAACCAGGGTTT", ref) == [(9, "sub", "C", "A")]
  # a base missing from a run of three C (positions 7 to 9): the gap is
  # placed at the start of the run, as variants are normalised
  assert cd.differences("ATGAAACCGGGTTT", ref) == [(7, "del", "C", "-")]


def test_residue():
  assert cd.residue("ATGAAACCC", 4) == (2, 2)
  assert cd.residue("ATGAAACC", 4) is None
  assert cd.residue("CTGAAACCC", 4) is None


def test_collinear():
  assert cd.collinear("ATGAAACCC", "ATGAAACCC")
  assert cd.collinear("ATGAATCCC", "ATGAAACCC")
  assert not cd.collinear("ATGAACCC", "ATGAAACCC")


def test_trimmed_position():
  untr = "ACGTACGTAC"
  assert sps.trimmed_position(untr, untr, 4) == 4
  # one base missing before position 4: it moves one to the left
  assert sps.trimmed_position(untr, "ACTACGTAC", 4) == 3


def test_best_match_and_primer_base():
  region = "TTTTTTTTTT" + PRIMER["uni12A"] + "CCCCCCCCCC"
  errors, form, index = sps.best_match(region, 12, PRIMER)
  assert (errors, form, index) == (0, "uni12A", 3)
  assert sps.is_primer("C", 3, PRIMER) == "yes"
  # the two forms differ at their fourth base: either base counts
  assert sps.is_primer("A", 4, PRIMER) == "both"
  assert sps.is_primer("A", None, PRIMER) == "NA"


def test_read_class():
  inside = {"ol": "internal", "ml": ("R1", 120)}
  assert flucut_site_reads.read_class(inside, "R1", 105, 18) == \
      "internal_covering"
  assert flucut_site_reads.read_class(inside, "R1", 120, 18) == \
      "internal_template"
  assert flucut_site_reads.read_class({"ol": "terminal"}, "R1", 5, 18) == \
      "terminal"
  assert flucut_site_reads.read_class({}, "R1", 5, 18) == "unknown"


def test_base_in():
  assert other_isolates.base_in("GGACGTTAC", "ACGTAC", 4) == "T"


def test_tags():
  t = tr.parse_tags(["fs:Z:+", "fl:Z:uni12r", "ol:Z:internal",
                     "ml:Z:PZ1.1:120:+"])
  assert t["fl"] == "uni12r" and t["ml"] == ("PZ1.1", 120)


def test_share_with_zero_total_is_na():
  assert summary_by_position.share(3, 4, 3) == 0.75
  assert summary_by_position.share(0, 0, 3) == "NA"


def test_files_of_a_run_and_irma_segments(tmp_path, monkeypatch):
  irma = tmp_path / "irma"
  irma.mkdir()
  for name in ("B_HA", "B_PB1", "A_HA_H5"):
    (irma / f"{name}.fasta").write_text(f">{name}\nATG\n")
  sample = {"untrimmed_irma_dir": str(irma), "untrimmed_bam_path": "u.bam",
            "trimmings_dir": "/t"}
  monkeypatch.setattr(tr, "_sample", lambda run: sample)
  # a column of the sample wins; else the layout of trimmings_dir
  assert tr.run_file("r", "untrimmed", "bam") == "u.bam"
  assert tr.run_file("r", "flucut", "bam") == "/t/flucut.bam"
  assert tr.run_file("r", "flucut", "summary") == \
      "/t/flucut/flucut_summary.json"
  assert [s for s, _ in tr.irma_segments("r")] == ["HA_H5", "HA", "PB1"]
  assert tr.irma_fasta("r", "untrimmed", "HA").endswith("B_HA.fasta")
  assert tr.irma_fasta("r", "untrimmed", "NA") is None


def test_counts_of_changes():
  diffs = [dict(run="r1", segment="HA_H5", type="sub", residue="351"),
           dict(run="r1", segment="PB2", type="del", residue="NA"),
           dict(run="r2", segment="HA", type="sub", residue="12")]
  summary = [dict(run="r1", type="sub", aa_untrimmed="I", aa_trimmed="K",
                  untrimmed_is_primer_base="yes", trimmed_is_primer_base="no",
                  flucut_primer_index="3"),
             dict(run="r1", type="del", aa_untrimmed="I", aa_trimmed="-",
                  untrimmed_is_primer_base="NA", trimmed_is_primer_base="NA",
                  flucut_primer_index="-5"),
             dict(run="r2", type="sub", aa_untrimmed="L", aa_trimmed="L",
                  untrimmed_is_primer_base="yes", trimmed_is_primer_base="yes",
                  flucut_primer_index="NA")]
  c = change_counts.counts(["r1"], diffs, summary, 12)
  assert (c["runs"], c["runs_with_change"], c["positions"]) == (1, 1, 2)
  assert (c["substitutions"], c["deletions"]) == (1, 1)
  assert (c["primer_base_positions"], c["flucut_site_positions"]) == (1, 1)
  assert (c["missense_changes"], c["ha_residue_351_positions"]) == (1, 1)
  assert change_counts.counts(["r3"], diffs, summary, 12)["runs"] == 1


def test_a_run_with_consensus_records_is_not_an_isolate(monkeypatch):
  rows = {"r1": {"records": "consensus"}, "r2": {},
          "r3": {"records": "isolate"}}
  monkeypatch.setattr(tr, "_sample", lambda run: rows[run])
  assert [other_isolates.has_isolate(r) for r in rows] == [False, True, True]
