"""collect reads the per-sample directories the samples table names,
and writes nothing when it finds no input."""

import os

import pytest

from sample_runner import collect as cl
from sample_runner.settings import load_settings
from sample_runner.steps import Sample

SAMPLES = ("sample\treads_source\treads_1\tsite_dir\tconsensus_dir\n"
           "runA/barcode01\tporechop\treads/BC01.fastq.gz\t"
           "tables/site/runA/barcode01\ttables/consensus/runA/barcode01\n"
           "runA/barcode02\tporechop\treads/BC02.fastq.gz\t\t\n")


@pytest.fixture
def named_dirs(dataset, tmp_path):
    """The dataset of conftest, its first sample with its own site_dir
    and consensus_dir, the second with the default ones."""
    (tmp_path / "samples.tsv").write_text(SAMPLES)
    return dataset


def write_tsv(path, text):
    os.makedirs(os.path.dirname(path), exist_ok=True)
    with open(path, "w") as handle:
        handle.write(text)


def test_the_named_directories_are_read(named_dirs, tmp_path):
    out = str(tmp_path / "out")
    samples = [Sample(r, load_settings(named_dirs), out)
               for r in load_settings(named_dirs).dataset.samples]
    assert samples[0].consensus_dir == str(
        tmp_path / "tables/consensus/runA/barcode01")
    assert samples[1].consensus_dir == os.path.join(
        out, "runA/barcode02", "consensus")
    write_tsv(os.path.join(samples[0].site_dir, "ha_site.tsv"),
              "sample_id\tlabel\nrunA/barcode01\tflucut\n")
    write_tsv(os.path.join(samples[1].site_dir, "ha_site.tsv"),
              "sample_id\tlabel\nrunA/barcode02\tflucut\n")
    for s in samples:
        write_tsv(os.path.join(s.consensus_dir, "segments.tsv"),
                  f"sample_id\tpair\tsegment\tstatus\n"
                  f"{s.sid}\ttrimming\t4\tcompared\n")
    site = cl.site_table(samples, "ha_site.tsv")
    assert sorted(site.sample_id) == ["runA/barcode01", "runA/barcode02"]
    tables = cl.read_consensus(samples)
    assert sorted(tables["segments"].sample_id) == ["runA/barcode01",
                                                    "runA/barcode02"]


def test_no_input_writes_nothing(named_dirs, tmp_path):
    out = tmp_path / "out"
    (out / "tables").mkdir(parents=True)
    kept = out / "tables" / "consensus_changes.tsv"
    kept.write_text("sample_id\tpair\nrunA/barcode01\ttrimming\n")
    with pytest.raises(cl.NothingToCollect, match="site table"):
        cl.collect(named_dirs, str(out))
    assert kept.read_text().endswith("trimming\n")
    assert sorted(os.listdir(out / "tables")) == ["consensus_changes.tsv"]


def test_no_comparison_writes_nothing(named_dirs, tmp_path, monkeypatch):
    out = str(tmp_path / "out")
    s = Sample(load_settings(named_dirs).dataset.samples[0],
               load_settings(named_dirs), out)
    write_tsv(os.path.join(s.site_dir, "ha_site.tsv"),
              "sample_id\tlabel\nrunA/barcode01\tflucut\n")
    with pytest.raises(cl.NothingToCollect, match="compared"):
        cl.collect(named_dirs, out)
    assert not os.path.exists(os.path.join(out, "tables"))


def test_collect_writes_the_tables(named_dirs, tmp_path, monkeypatch):
    out = str(tmp_path / "out")
    settings = load_settings(named_dirs)
    s = Sample(settings.dataset.samples[0], settings, out)
    write_tsv(os.path.join(s.site_dir, "ha_site.tsv"),
              "sample_id\tlabel\nrunA/barcode01\tflucut\n")
    write_tsv(os.path.join(s.consensus_dir, "segments.tsv"),
              "sample_id\tpair\tsegment\tstatus\n"
              "runA/barcode01\ttrimming\t4\tcompared\n")
    seen = {}
    monkeypatch.setattr(cl, "write_consensus",
                        lambda outdir, tables: seen.update(tables))
    cl.collect(named_dirs, out)
    assert len(seen["segments"]) == 1
    tables = os.path.join(out, "tables")
    assert sorted(os.listdir(tables)) == ["site.tsv", "steps.tsv"]
