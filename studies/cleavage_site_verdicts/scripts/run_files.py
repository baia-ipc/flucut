"""The dataset and the settings of a run, and the names of its tables.

run.sh exports DATASET (the dataset file) and SETTINGS (the settings
file); the scripts read both from the environment, as the other
evaluations do.
"""

import os

from studylib.dataset import Dataset, is_path_column
from studylib.settings import load

SITES = "sites.tsv"
READINGS = "site_readings.tsv"


def dataset() -> Dataset:
  return Dataset(os.environ["DATASET"])


def settings() -> dict:
  return load(os.environ["SETTINGS"])


def thresholds(conf: dict) -> tuple[int, float, float]:
  """The three thresholds of the rule, from the settings."""
  t = conf["thresholds"]
  return (int(t["min_reads"]), float(t["min_support"]),
          float(t["min_control_support"]))


def sample_columns(ds: Dataset) -> list[str]:
  """The columns of the dataset worth carrying into the tables: all but
  the sample itself, the paths and the options given to flucut."""
  return [c for c in ds.columns
          if c not in ("sample", "flucut_options") and not is_path_column(c)]
