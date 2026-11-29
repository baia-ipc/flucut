"""The dataset file: dataset.yaml and its table of samples.

The same format as the evaluations in code/studies read
(studies/lib/studylib/dataset.py): `name`, `virus` (A or B), `samples`
(a tab-separated table with a column `sample`), and the sections
`tools` (programs of this machine) and `pipeline` (the settings of
sample-runner, see settings.py). Paths in dataset.yaml and in the path
columns of the table (reads_1, reads_2, and any column ending in _path
or _dir) are absolute or relative to the directory of dataset.yaml;
they are returned absolute.
"""

import csv
import os

import yaml

PATH_COLUMNS = {"reads_1", "reads_2"}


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
        with open(self.path) as handle:
            self.meta = yaml.safe_load(handle) or {}
        for key in ("name", "samples"):
            if key not in self.meta:
                raise DatasetError(f"{self.path}: no '{key}'")
        self.name = str(self.meta["name"])
        self.virus = str(self.meta.get("virus", "A"))
        self.columns, self.samples = self._samples()

    def resolve(self, path) -> str:
        """<path> absolute (relative: to the directory of dataset.yaml);
        empty stays empty."""
        if not path:
            return ""
        path = os.path.expanduser(str(path))
        return path if os.path.isabs(path) else \
            os.path.normpath(os.path.join(self.dir, path))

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
                    row[c] = self.resolve(row[c])
        return columns, sorted(rows, key=lambda r: r["sample"])

    def tool(self, name: str) -> str:
        """A program of the `tools` section, its path absolute."""
        tools = self.meta.get("tools") or {}
        if name not in tools:
            raise DatasetError(f"{self.path}: no program '{name}' in "
                               f"tools")
        return self.resolve(tools[name])

    def require(self, columns) -> None:
        missing = [c for c in columns if c not in self.columns]
        if missing:
            raise DatasetError(f"{self.path}: the samples have no column "
                               + ", ".join(missing))
