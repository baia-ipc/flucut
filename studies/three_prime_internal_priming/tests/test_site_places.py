"""Tests that the place labels the scripts filter on are those of the
listed_sites.tsv that read_classification_vs_mapping writes, and that an
empty selection stops the run."""

import os
import sys

import pandas as pd
import pytest

sys.path.insert(0, os.path.join(os.path.dirname(__file__), "..", "scripts"))

import pileup_sites  # noqa: E402
import site_places  # noqa: E402
from site_distribution import agreement_by_distance  # noqa: E402


def listed_sites_of_the_classification_study(tmp_path) -> pd.DataFrame:
  """A small listed_sites.tsv written by the code of the classification
  study: one site at the terminus window and one beyond it."""
  rows = [["S1", "HA", "r1", "3'", 1000, 100, 90],
          ["S1", "HA", "r1", "3'", 500, 100, 90]]
  pd.DataFrame(rows, columns=[
    "sample_id", "gene", "reference", "end", "position", "reads_mapping",
    "reads_flucut"]).to_csv(tmp_path / "internal_sites.tsv", sep="\t",
                            index=False)
  # reference length 1010, terminus 12 bases: distances -3 and 497
  refs = {"S1": {"r1": (1010, 12, 13)}}
  _, listed = agreement_by_distance(str(tmp_path), refs)
  listed.to_csv(tmp_path / "listed_sites.tsv", sep="\t", index=False)
  return pd.read_csv(tmp_path / "listed_sites.tsv", sep="\t",
                     keep_default_na=False)


def test_the_labels_exist_in_the_table(tmp_path):
  listed = listed_sites_of_the_classification_study(tmp_path)
  places = set(listed["place"])
  assert places == {site_places.NEAR_LABEL, site_places.FAR_LABEL}
  far = site_places.require_far_sites(listed)
  assert list(far["position"]) == [500]


def test_the_window_is_in_the_label():
  assert str(site_places.WINDOW_BASES) in site_places.FAR_LABEL
  assert site_places.FAR_ITEM == f"beyond_{site_places.WINDOW_BASES}_bases"


def test_no_far_site_stops(tmp_path):
  listed = listed_sites_of_the_classification_study(tmp_path)
  near_only = listed[listed["place"] == site_places.NEAR_LABEL]
  with pytest.raises(site_places.EmptySelection, match="labelled"):
    site_places.require_far_sites(near_only)
  with pytest.raises(site_places.EmptySelection, match="labelled"):
    pileup_sites.recurrent_sites(near_only)


def test_other_labels_stop_with_the_labels_found():
  sites = pd.DataFrame({"end": ["3'"], "place": ["beyond 60 bases"]})
  with pytest.raises(site_places.EmptySelection, match="beyond 60 bases"):
    pileup_sites.recurrent_sites(sites)
