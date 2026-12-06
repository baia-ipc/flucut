"""Tests of the mapping of 3' sites onto the consensus and of the
changes at a site."""

import os
import sys

import pandas as pd

sys.path.insert(0, os.path.join(os.path.dirname(__file__), "..", "scripts"))

import map_sites  # noqa: E402
import site_places  # noqa: E402
import pytest  # noqa: E402
from site_places import EmptySelection, FAR_LABEL, NEAR_LABEL  # noqa: E402

REF = "ACGTTGCAAGCTTAGGCATCCGATTACAGGTCAAGT"
CONSENSUS = "GGG" + REF       # the consensus starts 3 bases before


def table(rows, columns):
  return pd.DataFrame(rows, columns=columns)


def test_site_and_change(tmp_path):
  irma = tmp_path / "run"
  irma.mkdir()
  (irma / "A_HA_H3.fasta").write_text(f">A_HA_H3\n{CONSENSUS}\n")
  clf = tmp_path / "classifier"
  clf.mkdir()
  (clf / "references.fasta").write_text(f">ref1\n{REF}\n")
  (tmp_path / "samples.tsv").write_text(
    f"sample\tirma_untrimmed_dir\tclassifier_dir\nS1\t{irma}\t{clf}\n")
  sites = ["sample_id", "gene", "reference", "end", "position", "from", "to",
           "primer_template_mismatches", "rank_in_sample", "reads_mapping",
           "reads_flucut", "site_position", "distance", "place"]
  table([["S1", "HA", "ref1", "3'", 20, 18, 25, 2, 1, 500, 400, 20, 80,
          FAR_LABEL],
         ["S1", "HA", "ref1", "5'", 10, 8, 12, 2, 1, 50, 40, 10, 10,
          NEAR_LABEL]], sites).to_csv(
    tmp_path / "sites.tsv", sep="\t", index=False)
  cols = ["sample_id", "pair", "gene", "pos_before", "pos_after", "before",
          "after", "change", "depth_before", "depth_after", "verdict",
          "cause", "reads_start", "reads_end", "reads_through"]
  table([["S1", "trimming", "HA", 30, 30, "A", "G", "A>G", 100, 90, "v", "c",
          0, 12, 80],
         ["S1", "trimming", "HA", 200, 200, "A", "G", "A>G", 100, 90, "v",
          "c", 0, 0, 80],
         ["S1", "deletion_reads", "HA", 30, 30, "A", "G", "A>G", 100, 90, "v",
          "c", 0, 0, 80]], cols).to_csv(
    tmp_path / "changes.tsv", sep="\t", index=False)
  out = tmp_path / "out"
  map_sites.main(str(tmp_path / "samples.tsv"), str(tmp_path / "sites.tsv"),
                 str(tmp_path / "changes.tsv"), str(out))
  mapped = pd.read_csv(out / "sites_3p_mapped.tsv", sep="\t")
  assert len(mapped) == 1 and mapped["irma_pos"][0] == 23
  near = pd.read_csv(out / "consensus_changes_near_3p_sites.tsv", sep="\t")
  assert list(near["pos_before"]) == [30] and near["dist_from_site"][0] == 7
  summary = dict(pd.read_csv(out / "overlap_summary.tsv", sep="\t").values)
  assert summary["changes_trimming"] == 2
  assert summary["changes_at_a_3p_site"] == 1


def test_far_changes_are_counted_under_the_item_of_the_window(tmp_path):
  summary = dict(map_sites.summary(
    pd.DataFrame(), pd.DataFrame({"gene": [], "position": [], "irma_pos": []}),
    0, 0, pd.DataFrame(), pd.DataFrame()))
  item = "changes_at_a_site_beyond_%d_bases_with_end_reads" % \
    site_places.WINDOW_BASES
  assert item in summary


def run_with_sites(tmp_path, place, changes_pos=30):
  """map_sites.main on one 3' site with the given place label."""
  irma = tmp_path / "run"
  irma.mkdir()
  (irma / "A_HA_H3.fasta").write_text(f">A_HA_H3\n{CONSENSUS}\n")
  clf = tmp_path / "classifier"
  clf.mkdir()
  (clf / "references.fasta").write_text(f">ref1\n{REF}\n")
  (tmp_path / "samples.tsv").write_text(
    f"sample\tirma_untrimmed_dir\tclassifier_dir\nS1\t{irma}\t{clf}\n")
  pd.DataFrame([["S1", "HA", "ref1", "3'", 20, 500, 400, 20, place]],
               columns=["sample_id", "gene", "reference", "end", "position",
                        "reads_mapping", "reads_flucut", "site_position",
                        "place"]).to_csv(tmp_path / "sites.tsv", sep="\t",
                                         index=False)
  pd.DataFrame([["S1", "trimming", "HA", changes_pos, changes_pos, "A", "G",
                 "A>G", 100, 90, "v", "c", 0, 12, 80]],
               columns=["sample_id", "pair", "gene", "pos_before",
                        "pos_after", "before", "after", "change",
                        "depth_before", "depth_after", "verdict", "cause",
                        "reads_start", "reads_end", "reads_through"]
               ).to_csv(tmp_path / "changes.tsv", sep="\t", index=False)
  map_sites.main(str(tmp_path / "samples.tsv"), str(tmp_path / "sites.tsv"),
                 str(tmp_path / "changes.tsv"), str(tmp_path / "out"))


def test_stops_when_no_site_has_the_far_label(tmp_path):
  with pytest.raises(EmptySelection, match="labelled"):
    run_with_sites(tmp_path, "beyond 60 bases")


def test_stops_when_no_change_is_at_a_site(tmp_path):
  with pytest.raises(EmptySelection, match="join"):
    run_with_sites(tmp_path, FAR_LABEL, changes_pos=300)
