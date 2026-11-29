"""The runs of the dataset with their trimmings, the settings, and small
helpers shared by the scripts.

The dataset file is the one in the environment variable DATASET, the
settings file the one in SETTINGS (both set by run.sh). Each run (a
sample of the dataset) has a trimmings_dir with the untrimmed reads and
those of each arm of the resource `trimmings` (see README.md).
"""

import functools
import gzip
import os

from studylib import settings as study_settings
from studylib.dataset import Dataset, read_table
from Bio import SeqIO

UNTRIMMED = "untrimmed"


@functools.cache
def dataset():
  return Dataset(os.environ["DATASET"])


@functools.cache
def settings():
  return study_settings.load(os.environ["SETTINGS"])


def setting(key):
  return settings()[key]


def runs():
  return [s["sample"] for s in dataset().samples]


def _sample(run):
  return next(s for s in dataset().samples if s["sample"] == run)


def run_dir(run):
  return _sample(run)["trimmings_dir"]


def isolate_fasta(run):
  return _sample(run)["isolate_path"]


@functools.cache
def trimmings():
  """The arms of the dataset: [{arm, program, references, ...}], sorted
  by arm."""
  rows = read_table(dataset().get("resources.trimmings"))[1]
  return sorted(rows, key=lambda r: r["arm"])


def arms():
  return [t["arm"] for t in trimmings()]


def flucut_arms():
  """The flucut arms given references: {arm: path of the references, or
  None for the isolate's own records}."""
  out = {}
  for t in trimmings():
    ref = t.get("references", "")
    if ref == "isolate":
      out[t["arm"]] = None
    elif ref:
      out[t["arm"]] = dataset().get(f"resources.{ref}")
  return out


def isolate_arm():
  """The flucut arm given the isolate's records: the positions of its
  read tags are those of the alignments."""
  arm = [a for a, ref in flucut_arms().items() if ref is None]
  if len(arm) != 1:
    raise SystemExit("the dataset must have one flucut arm given the "
                     "isolate's records (references: isolate)")
  return arm[0]


def optional_resource(name):
  """The path of a resource of the dataset, None if it has none."""
  return (dataset().meta.get("resources") or {}).get(name) and \
      dataset().get(f"resources.{name}")


def left_primer():
  """The forms of the primer of the amplicons' left (5') end: {name:
  sequence}."""
  return {r.description: str(r.seq).upper() for r in
          SeqIO.parse(dataset().get("resources.left_primer"), "fasta")}


def parse_tags(fields):
  """The tags of a title line written by flucut, {tag: value} (values as
  strings; ml as (reference, position))."""
  t = {x[:2]: x[5:] for x in fields}
  if "ml" in t:
    ref, pos, _ = t["ml"].split(":")
    t["ml"] = (ref, int(pos))
  return t


def flucut_tags(run, arm):
  """The tags flucut wrote on the reads it kept, for the reads it did not
  split: {read name: {tag: value}}. Reads written in several parts are
  left out; their names are returned as the second value."""
  tags, split = {}, set()
  with gzip.open(f"{run_dir(run)}/{arm}.fastq.gz", "rt") as f:
    for i, line in enumerate(f):
      if i % 4:
        continue
      fields = line.rstrip("\n").split("\t")
      name = fields[0][1:].split()[0]
      if any(x.startswith("sp:") for x in fields[1:]):
        split.add(name.rsplit("_", 1)[0])
        continue
      tags[name] = parse_tags(fields[1:])
  return tags, split
