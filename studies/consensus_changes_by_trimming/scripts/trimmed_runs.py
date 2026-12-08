"""The runs of the dataset with their trimmings, the settings, and small
helpers shared by the scripts.

The dataset file is the one in the environment variable DATASET, the
settings file the one in SETTINGS (both set by run.sh). The files of a
run (a sample of the dataset) are the untrimmed reads and those of each
arm of the resource `trimmings`: all in the run's trimmings_dir, or each
named by a column of the sample (see README.md).
"""

import functools
import glob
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


def sample_value(run, column, default="-"):
  """The value of a column of the run's row (default if it has none)."""
  return _sample(run).get(column) or default


def run_dir(run):
  return _sample(run)["trimmings_dir"]


# the files of a run and an arm: what -> (the sample's column naming the
# file, the file in trimmings_dir)
FILES = {"fastq": ("fastq_path", "{arm}.fastq.gz"),
         "bam": ("bam_path", "{arm}.bam"),
         "irma": ("irma_dir", "irma_{arm}"),
         "summary": ("summary_path", "{arm}/flucut_summary.json")}


def run_file(run, arm, what):
  """The reads (fastq), their mapping (bam), the IRMA run (irma) or the
  flucut summary (summary) of an arm of a run: the column <arm>_<what
  column> of the sample if it has one, else the file in its
  trimmings_dir."""
  column, layout = FILES[what]
  sample = _sample(run)
  if sample.get(f"{arm}_{column}"):
    return sample[f"{arm}_{column}"]
  if not sample.get("trimmings_dir"):
    raise SystemExit(f"{run}: no column {arm}_{column} and no trimmings_dir")
  return f"{sample['trimmings_dir']}/" + layout.format(arm=arm)


def irma_segments(run, arm=UNTRIMMED):
  """The segments of an arm's IRMA run, A or B: [(segment, path of its
  consensus)] sorted (A_HA_H5.fasta: HA_H5; B_HA.fasta: HA)."""
  folder = run_file(run, arm, "irma")
  return [(os.path.basename(f)[2:-6], f)
          for f in sorted(glob.glob(f"{folder}/[AB]_*.fasta"))]


def irma_fasta(run, arm, segment):
  """The consensus of a segment in an arm's IRMA run (None if IRMA made
  none)."""
  folder = run_file(run, arm, "irma")
  for virus in "AB":
    path = f"{folder}/{virus}_{segment}.fasta"
    if os.path.exists(path):
      return path
  return None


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
  """The flucut arm given the isolate's records (its read tags are on the
  coordinates of the alignments), None if the dataset has none."""
  arm = [a for a, ref in flucut_arms().items() if ref is None]
  if len(arm) > 1:
    raise SystemExit("the dataset has more than one flucut arm given "
                     "the isolate's records (references: isolate)")
  return arm[0] if arm else None


def bam_arm():
  """The arm whose reads are compared with the untrimmed reads in the
  whole-genome scan: the arm given the isolate's records, else the
  trimmed arm of the settings."""
  return isolate_arm() or setting("trimmed_arm")


def sites_arm():
  """The flucut arm whose reported sites go into the summary."""
  return bam_arm()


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
  with gzip.open(run_file(run, arm, "fastq"), "rt") as f:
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
