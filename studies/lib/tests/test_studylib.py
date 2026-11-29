"""Tests of the shared code: dataset files, settings, written
pieces, tables."""

import os
import textwrap

import pytest

from studylib import dataset, pieces, settings, tables


def write(path, text):
  with open(path, "w") as f:
    f.write(textwrap.dedent(text))


@pytest.fixture
def ds_dir(tmp_path):
  write(tmp_path / "dataset.yaml", """\
      name: tiny
      samples: samples.tsv
      isolates: isolates.tsv
      resources:
        sites: sites.tsv
      tools:
        irma: /opt/irma/IRMA
        db: tools/db
      """)
  write(tmp_path / "samples.tsv",
        "sample\treads_1\tflucut_dir\tgroup\n"
        "s2\treads/s2.fastq.gz\t/abs/flucut\tb\n"
        "s1\treads/s1.fastq.gz\t\ta\n")
  write(tmp_path / "isolates.tsv", "sample\tisolate\ns1\tx\ns1\ty\n")
  return tmp_path


def test_dataset_paths_and_order(ds_dir):
  ds = dataset.Dataset(str(ds_dir / "dataset.yaml"))
  assert ds.name == "tiny" and ds.virus == "A"
  assert [s["sample"] for s in ds.samples] == ["s1", "s2"]
  assert ds.samples[0]["reads_1"] == str(ds_dir / "reads/s1.fastq.gz")
  assert ds.samples[1]["flucut_dir"] == "/abs/flucut"
  assert ds.samples[0]["flucut_dir"] == ""        # empty stays empty
  assert ds.samples[0]["group"] == "a"            # not a path column
  assert len(ds.isolates) == 2
  assert ds.get("resources.sites") == str(ds_dir / "sites.tsv")
  assert ds.get("tools.irma") == "/opt/irma/IRMA"
  assert ds.get("tools.db") == str(ds_dir / "tools/db")
  with pytest.raises(dataset.DatasetError, match="no program 'dorado'"):
    ds.get("tools.dorado")


def test_dataset_rows_and_require(ds_dir):
  ds = dataset.Dataset(str(ds_dir / "dataset.yaml"))
  assert ds.rows(["sample", "group"], ["truth"]) == [["s1", "a", ""],
                                                     ["s2", "b", ""]]
  with pytest.raises(dataset.DatasetError, match="column 'truth'"):
    ds.require(["sample", "truth"])
  ds.require(["sample"], ["sites"], ["irma"])
  with pytest.raises(dataset.DatasetError, match="program 'nextclade'"):
    ds.require(["sample"], tools=["irma", "nextclade"])
  with pytest.raises(dataset.DatasetError, match="resource 'panel'"):
    ds.require([], ["panel"])


def test_dataset_duplicate_samples(ds_dir):
  with open(ds_dir / "samples.tsv", "a") as f:
    f.write("s1\tr\t\ta\n")
  with pytest.raises(dataset.DatasetError, match="more than once: s1"):
    dataset.Dataset(str(ds_dir / "dataset.yaml"))


def test_dataset_command_line(ds_dir, capsys):
  path = str(ds_dir / "dataset.yaml")
  assert dataset.main(["samples", path, "--columns", "sample",
                       "--optional", "group,nothing"]) == 0
  assert capsys.readouterr().out == "s1\ta\t\ns2\tb\t\n"
  assert dataset.main(["check", path, "--columns", "truth"]) == 1


def test_settings(tmp_path, capsys):
  write(tmp_path / "s.yaml", """\
      arms:
        - name: a
          options: [-s, auto]
        - name: b
      end_region: {default: 160}
      """)
  path = str(tmp_path / "s.yaml")
  assert settings.main(["get", path, "end_region.default"]) == 0
  assert settings.main(["get", path, "missing", "--default", "x"]) == 0
  assert settings.main(["list", path, "arms", "--fields",
                        "name,options"]) == 0
  assert capsys.readouterr().out == "160\nx\na\t-s auto\nb\t\n"
  assert settings.main(["get", path, "missing"]) == 1


def test_pieces(tmp_path):
  assert pieces.base_name("read7") == "read7"
  assert pieces.base_name("read7_2") == "read7"
  assert pieces.base_name("read7_1_j2") == "read7"
  assert pieces.kept_positions("AACCGGTT", ["CCG", "TT"]) == {2, 3, 4, 6, 7}
  assert pieces.kept_positions("AACCGGTT", ["CCA"]) is None
  write(tmp_path / "r.fastq", "@r1_1 x\nACG\n+\nIII\n@r1_2\nTT\n+\nII\n")
  assert pieces.kept_sets(str(tmp_path / "r.fastq")) == {"r1": ["ACG", "TT"]}
  assert os.path.exists(tmp_path / "r.fastq")


def test_tables(tmp_path):
  path = str(tmp_path / "t.tsv")
  tables.write_tsv(path, [{"a": 1, "b": True, "c": 0.123456},
                          {"a": 2, "b": False, "c": 1.0}])
  assert open(path).read() == "a\tb\tc\n1\tyes\t0.1235\n2\tno\t1\n"
  rows = tables.read_tsv(path)
  assert rows[0] == {"a": "1", "b": "yes", "c": "0.1235"}
  # a row missing a column gets an empty field, and the columns given win
  tables.write_tsv(path, [{"a": 1}], ["a", "b"])
  assert open(path).read() == "a\tb\n1\t\n"
  assert tables.as_float("x") == 0.0 and tables.as_float("1.5") == 1.5
  assert tables.as_int("2.0") == 2 and tables.as_int("") == 0


def test_read_frame_keeps_na(tmp_path):
  path = tmp_path / "t.tsv"
  path.write_text("segment\tn\tnote\nNA\t1\tnan\nHA\t\tN/A\n")
  t = tables.read_frame(str(path))
  assert list(t["segment"]) == ["NA", "HA"]
  assert list(t["note"]) == ["nan", "N/A"]
  assert list(t["n"]) == ["1", ""]
  t = tables.read_frame(str(path), empty_is_missing=True)
  assert list(t["segment"]) == ["NA", "HA"]
  assert t["n"].iloc[0] == 1 and t["n"].isna().iloc[1]
  t = tables.read_frame(str(path), dtype=str)
  assert list(t["n"]) == ["1", ""]
