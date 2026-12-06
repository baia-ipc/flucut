"""Tests of the mapping of 3' sites onto the consensus and of the
changes at a site."""

import os
import sys

import pandas as pd

sys.path.insert(0, os.path.join(os.path.dirname(__file__), "..", "scripts"))

import map_sites  # noqa: E402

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
          "beyond 60 bases"],
         ["S1", "HA", "ref1", "5'", 10, 8, 12, 2, 1, 50, 40, 10, 10,
          "within 60 bases"]], sites).to_csv(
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
