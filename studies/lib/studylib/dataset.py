"""The dataset file of an evaluation: dataset.yaml and the tables beside it.

A dataset is a directory (outside the repository) with:

  dataset.yaml   name, description, virus, and the files below by name
  samples.tsv    one row per sample (column `sample`, unique)
  isolates.tsv   optional: the isolates of each sample (several allowed)

dataset.yaml:

  name: public_protocol_runs
  description: ...
  virus: A                 # A or B (default A)
  samples: samples.tsv     # relative to dataset.yaml, or absolute
  isolates: isolates.tsv   # optional
  processing: processing/  # optional: the output of sample_processing
  resources:               # optional: other files an evaluation needs
    sites: sites.tsv
  tools:                   # optional: the programs and databases of this
    irma: /opt/irma/IRMA   # machine an evaluation runs, by name
  pipeline:                # optional: the settings of
    irma_module: ...       # eval-tools/sample-runner (its docs/dataset.md)

Two kinds of path appear. The files of the definition itself (`samples`,
`isolates`, and the other keys of PATH_KEYS) sit beside dataset.yaml, and a
relative one is read from there. Everything that points into the data tree,
that is the path columns of the tables (PATH_COLUMNS, and any column ending
in _path or _dir) and the entries of `resources`, is written from the root
of the data tree, as in

  datasets/public_runs/readsets/SRR36760506/SRR36760506.fastq.gz
  processed/IRMA/flucut-default/public_runs/SRR36760506
  references/flucut_builtin_references/flu-ab-references-v3-v1.fasta

so that it does not depend on where the definition is kept. The root is
$FLUCUT_DATA if set, otherwise the first directory above dataset.yaml that
holds both `datasets/` and `processed/`, and failing that the directory of
dataset.yaml, so that a dataset kept whole in one directory still works. Absolute paths are taken as they
are, and all paths are returned absolute.

Command line (for the run.sh of the evaluations):

  python -m studylib.dataset check <dataset.yaml> [--columns a,b]
      [--resources x,y] [--tools a,b]
  python -m studylib.dataset samples <dataset.yaml> --columns a,b
      [--optional c,d]
  python -m studylib.dataset get <dataset.yaml> <key>

`samples` prints the requested columns, tab-separated, without a header,
one row per sample sorted by sample; an --optional column missing from the
table is printed empty. `get` prints a top-level value or a resource
(`resources.<name>`), or a program (`tools.<name>`), paths made absolute.
"""

import argparse
import csv
import os
import sys

import yaml

PATH_COLUMNS = {"reads_1", "reads_2", "truth"}
PATH_KEYS = {"samples", "isolates", "processing"}
VIRUSES = {"A", "B"}
# the sections of named paths: resources (files) and tools (programs)
SECTIONS = {"resources": "resource", "tools": "program"}


class DatasetError(Exception):
  """a dataset file which does not provide what is asked of it"""


def is_path_column(name):
  return name in PATH_COLUMNS or name.endswith("_path") \
      or name.endswith("_dir")


def read_table(path):
  """the rows of a tab-separated table with a header, as dicts (all
  values strings: no NA conversion)"""
  with open(path, newline="") as f:
    reader = csv.DictReader(f, delimiter="\t")
    if reader.fieldnames is None:
      raise DatasetError(f"{path}: empty table")
    return reader.fieldnames, list(reader)


class Dataset:
  """a dataset.yaml with its tables"""

  def __init__(self, path):
    self.path = os.path.abspath(path)
    self.dir = os.path.dirname(self.path)
    self._data_root = None
    with open(self.path) as f:
      self.meta = yaml.safe_load(f) or {}
    for key in ("name", "samples"):
      if key not in self.meta:
        raise DatasetError(f"{self.path}: no '{key}'")
    self.name = str(self.meta["name"])
    self.virus = str(self.meta.get("virus", "A"))
    if self.virus not in VIRUSES:
      raise DatasetError(f"{self.path}: virus '{self.virus}' is not "
                         f"one of {sorted(VIRUSES)}")
    self.columns, self.samples = self._table("samples")
    if "sample" not in self.columns:
      raise DatasetError(f"{self.meta['samples']}: no column 'sample'")
    names = [s["sample"] for s in self.samples]
    dups = sorted({n for n in names if names.count(n) > 1})
    if dups:
      raise DatasetError(f"{self.meta['samples']}: samples given more "
                         f"than once: {', '.join(dups)}")
    self.samples.sort(key=lambda s: s["sample"])
    self.isolates = self._table("isolates")[1] \
        if "isolates" in self.meta else []

  def resolve(self, path):
    """<path> absolute (relative ones: beside dataset.yaml); empty stays
    empty"""
    return self._absolute(path, self.dir)

  def in_data(self, path):
    """<path> absolute (relative ones: from the root of the data tree);
    empty stays empty"""
    return self._absolute(path, self.data_root())

  def data_root(self):
    """the root of the data tree: $FLUCUT_DATA, the first directory above
    dataset.yaml holding both `datasets/` and `processed/`, or the
    directory of dataset.yaml"""
    if self._data_root is None:
      given = os.environ.get("FLUCUT_DATA")
      if given:
        self._data_root = os.path.abspath(os.path.expanduser(given))
      else:
        d = os.path.abspath(self.dir)
        self._data_root = d
        while True:
          if all(os.path.isdir(os.path.join(d, n))
                 for n in ("datasets", "processed")):
            self._data_root = d
            break
          up = os.path.dirname(d)
          if up == d:
            break
          d = up
    return self._data_root

  @staticmethod
  def _absolute(path, base):
    if not path:
      return path
    path = os.path.expanduser(str(path))
    return path if os.path.isabs(path) else \
        os.path.normpath(os.path.join(base, path))

  def _table(self, key):
    columns, rows = read_table(self.resolve(self.meta[key]))
    for row in rows:
      for c in columns:
        if is_path_column(c):
          row[c] = self.in_data(row[c])
    return columns, rows

  def get(self, key):
    """a top-level value, `resources.<name>` or `tools.<name>`; paths
    absolute"""
    section, _, name = key.partition(".")
    if section in SECTIONS and name:
      have = self.meta.get(section) or {}
      if name not in have:
        raise DatasetError(f"{self.path}: no {SECTIONS[section]} '{name}'")
      return (self.in_data if section == "resources" else self.resolve)(
          have[name])
    if key not in self.meta:
      raise DatasetError(f"{self.path}: no '{key}'")
    value = self.meta[key]
    return self.resolve(value) if key in PATH_KEYS else value

  def require(self, columns=(), resources=(), tools=()):
    """raise DatasetError naming every column, resource and program
    missing"""
    missing = [f"column '{c}'" for c in columns if c not in self.columns]
    for section, names in (("resources", resources), ("tools", tools)):
      have = self.meta.get(section) or {}
      missing += [f"{SECTIONS[section]} '{n}'" for n in names
                  if n not in have]
    if missing:
      raise DatasetError(f"{self.path} does not give: "
                         + ", ".join(missing))

  def rows(self, columns, optional=()):
    """the values of <columns> (and of <optional>, empty where the table
    has no such column) of each sample, sorted by sample"""
    self.require(columns)
    return [[s.get(c, "") for c in list(columns) + list(optional)]
            for s in self.samples]


def split_list(text):
  return [x for x in (text or "").split(",") if x]


def main(argv=None):
  parser = argparse.ArgumentParser(prog="python -m studylib.dataset")
  sub = parser.add_subparsers(dest="command", required=True)
  p = sub.add_parser("check")
  p.add_argument("dataset")
  p.add_argument("--columns", default="")
  p.add_argument("--resources", default="")
  p.add_argument("--tools", default="")
  p = sub.add_parser("samples")
  p.add_argument("dataset")
  p.add_argument("--columns", required=True)
  p.add_argument("--optional", default="")
  p = sub.add_parser("get")
  p.add_argument("dataset")
  p.add_argument("key")
  args = parser.parse_args(argv)
  try:
    ds = Dataset(args.dataset)
    if args.command == "check":
      ds.require(split_list(args.columns), split_list(args.resources),
                 split_list(args.tools))
    elif args.command == "samples":
      for row in ds.rows(split_list(args.columns),
                         split_list(args.optional)):
        print("\t".join(row))
    else:
      print(ds.get(args.key))
  except (DatasetError, OSError, yaml.YAMLError) as e:
    print(f"dataset: {e}", file=sys.stderr)
    return 1
  return 0


if __name__ == "__main__":
  sys.exit(main())
