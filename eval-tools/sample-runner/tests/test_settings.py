"""The dataset file and the settings read from it."""

import os

import pytest

from sample_runner.dataset import Dataset, DatasetError
from sample_runner import flucut_build
from sample_runner.settings import THREADS, load_settings


def test_paths_are_made_absolute(dataset):
    ds = Dataset(dataset)
    here = os.path.dirname(dataset)
    assert [s["sample"] for s in ds.samples] == ["runA/barcode01",
                                                 "runA/barcode02"]
    assert ds.samples[0]["reads_1"] == os.path.join(here, "reads",
                                                    "BC01.fastq.gz")
    assert ds.samples[0]["irma_full_templates_dir"] == ""
    assert ds.tool("flucut") == os.path.join(here, "bin", "flucut")
    assert ds.tool("irma") == "/opt/irma/IRMA"


def test_settings_with_defaults(dataset):
    s = load_settings(dataset)
    assert s.irma_module == "FLU-minion" and s.irma_tmpdir == "/scratch"
    assert s.threads == THREADS | {"irma": 2}
    assert s.markers_commit == "HEAD"
    assert s.classifier_references.endswith("/refs.fasta")
    assert s.site.residue == 4 and s.site.motif == (3, 5)
    assert s.site.table_name == "ha_site.tsv"


def test_a_missing_program_is_named(dataset):
    text = open(dataset).read().replace("  irma: /opt/irma/IRMA\n", "")
    with open(dataset, "w") as handle:
        handle.write(text)
    with pytest.raises(DatasetError, match="irma"):
        load_settings(dataset)


def test_a_site_needs_its_residue(dataset):
    text = open(dataset).read().replace("    residue: 4\n", "")
    with open(dataset, "w") as handle:
        handle.write(text)
    with pytest.raises(DatasetError, match="residue"):
        load_settings(dataset)


def without_flucut(dataset):
    text = open(dataset).read().replace("  flucut: bin/flucut\n", "")
    with open(dataset, "w") as handle:
        handle.write(text)


def test_flucut_defaults_to_the_one_built_here(dataset):
    without_flucut(dataset)
    s = load_settings(dataset)
    here = os.path.dirname(os.path.dirname(os.path.dirname(os.path.dirname(
        os.path.abspath(__file__)))))
    assert s.flucut == os.path.join(here, "bin", "flucut")
    assert flucut_build.REPOSITORY == here


def test_a_named_flucut_wins(dataset):
    s = load_settings(dataset)
    assert s.flucut == os.path.join(os.path.dirname(dataset), "bin",
                                    "flucut")


def test_flucut_not_built_is_said(dataset, tmp_path, monkeypatch):
    without_flucut(dataset)
    monkeypatch.setattr(flucut_build, "REPOSITORY", str(tmp_path / "repo"))
    s = load_settings(dataset)
    with pytest.raises(DatasetError, match="flucut is not built: run make "
                                           "in .*repo, or name a program"):
        flucut_build.require_built(s.flucut, s.dataset)


def test_a_named_flucut_is_not_checked_for_the_build(dataset, tmp_path,
                                                     monkeypatch):
    monkeypatch.setattr(flucut_build, "REPOSITORY", str(tmp_path / "repo"))
    s = load_settings(dataset)
    flucut_build.require_built(s.flucut, s.dataset)
