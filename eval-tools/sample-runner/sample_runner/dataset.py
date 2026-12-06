"""The dataset file: dataset.yaml and its table of samples.

The same format as the evaluations in code/studies read
(studies/lib/studylib/dataset.py): `name`, `virus` (A or B), `samples`
(a tab-separated table with a column `sample`), and the sections
`tools` (programs of this machine) and `pipeline` (the settings of
sample-runner, see settings.py). Two kinds of path appear, as in
studylib. The files of the definition itself (`samples`) sit beside
dataset.yaml. Everything that points into the data tree, that is the
path columns of the table (reads_1, reads_2, truth, and any column
ending in _path or _dir) and the programs of `tools`, is written from the
root of the data tree: $FLUCUT_DATA, else the first directory above dataset.yaml
holding both `datasets/` and `processed/`, else the directory of
dataset.yaml. Absolute paths are taken as they are, and all paths are
returned absolute.
"""

import csv
import os

import yaml

# the same columns as studylib (studies/lib/studylib/dataset.py); a test
# compares the two lists
PATH_COLUMNS = {"reads_1", "reads_2", "truth"}


class DatasetError(Exception):
    """A dataset file which does not give what is asked of it."""


def is_path_column(name: str) -> bool:
    return name in PATH_COLUMNS or name.endswith("_path") \
        or name.endswith("_dir")


class Dataset:
    """A dataset.yaml with its samples, sorted by name."""

    def __init__(self, path: str):
        self.path = os.path.abspath(path)
        self.dir = os.path.dirname(self.path)
        self._data_root = None
        with open(self.path) as handle:
            self.meta = yaml.safe_load(handle) or {}
        for key in ("name", "samples"):
            if key not in self.meta:
                raise DatasetError(f"{self.path}: no '{key}'")
        self.name = str(self.meta["name"])
        self.virus = str(self.meta.get("virus", "A"))
        self.columns, self.samples = self._samples()

    def resolve(self, path) -> str:
        """<path> absolute (relative: beside dataset.yaml); empty stays
        empty."""
        return self._absolute(path, self.dir)

    def in_data(self, path) -> str:
        """<path> absolute (relative: from the root of the data tree);
        empty stays empty."""
        return self._absolute(path, self.data_root())

    def data_root(self) -> str:
        """the root of the data tree: $FLUCUT_DATA, the first directory
        above dataset.yaml holding both `datasets/` and `processed/`, or
        the directory of dataset.yaml"""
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
    def _absolute(path, base) -> str:
        if not path:
            return ""
        path = os.path.expanduser(str(path))
        return path if os.path.isabs(path) else \
            os.path.normpath(os.path.join(base, path))

    def _samples(self) -> tuple[list[str], list[dict]]:
        table = self.resolve(self.meta["samples"])
        with open(table, newline="") as handle:
            reader = csv.DictReader(handle, delimiter="\t")
            columns, rows = reader.fieldnames or [], list(reader)
        if "sample" not in columns:
            raise DatasetError(f"{table}: no column 'sample'")
        names = [r["sample"] for r in rows]
        if len(set(names)) != len(names):
            raise DatasetError(f"{table}: a sample is given twice")
        for row in rows:
            for c in columns:
                if is_path_column(c):
                    row[c] = self.in_data(row[c])
        return columns, sorted(rows, key=lambda r: r["sample"])

    def tool(self, name: str) -> str:
        """A program of the `tools` section, its path absolute."""
        tools = self.meta.get("tools") or {}
        if name not in tools:
            raise DatasetError(f"{self.path}: no program '{name}' in "
                               f"tools")
        return self.in_data(tools[name])

    def require(self, columns) -> None:
        missing = [c for c in columns if c not in self.columns]
        if missing:
            raise DatasetError(f"{self.path}: the samples have no column "
                               + ", ".join(missing))
