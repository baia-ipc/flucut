"""The dataset, the settings and the output directory of a run.

run.sh exports DATASET (the dataset file), SETTINGS (the settings file)
and OUT (the output directory); the scripts read them from the
environment, as the other evaluations do.
"""

import os

from predictions_eval.flucut_names import STORED_NAMES, present_name
from site_motif import Site
from studylib.dataset import Dataset
from studylib.settings import load


def dataset():
  return Dataset(os.environ["DATASET"])


def settings():
  return load(os.environ["SETTINGS"])


def out():
  return os.environ["OUT"]


def site(conf):
  return Site(conf["site"])


def arms(conf):
  """The assemblies compared: (name, dataset column, description). The
  first is the one the reads are placed on."""
  return [(a["name"], a["directory"], a.get("description", ""))
          for a in conf["arms"]]


def sample_of(ds, name):
  for s in ds.samples:
    if s["sample"] == name:
      return s
  raise SystemExit(f"no sample '{name}' in {ds.path}")


def by_sample(name, *parts):
  """A file of one sample under results/by_sample/."""
  return os.path.join(out(), "results", "by_sample", name, *parts)


def classes(conf):
  return list(conf["reads"]["classes"])


def flucut_names(cls):
  """The names under which flucut's files and columns of a class can be:
  its present name and the other spellings (STORED_NAMES)."""
  present = present_name(cls)
  return [present] + [old for old, new in STORED_NAMES.items()
                      if new == present]
