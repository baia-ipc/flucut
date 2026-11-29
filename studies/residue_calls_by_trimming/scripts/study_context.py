"""The dataset, the settings and the outputs of each sample, shared by
the scripts.

The dataset file is the one in the environment variable DATASET, the
settings file the one in SETTINGS (both set by run.sh). From the dataset
the study takes, besides the samples table:

  resources.sample_sheet_manifest  the rows of the sample sheet (isolates,
                                   notes, whether the untrimmed assembly
                                   was made before) and the selection
  resources.sample_sheet_skipped   the rows of the sheet not analysed
  resources.flucut_subtypes        optional: the subtype flucut names for
                                   each sample
  resources.run_reports            optional: a directory with
                                   <run>/flucut_batch/flucut_report.html
  resources.classifier_reference_panel  the references the post-hoc mapping
                                   chose from
  pipeline.site                    the residue read (gene, residue, motif,
                                   codons, primed_codon, record)
  processed_with                   the flucut commits of the outputs

Each sample's outputs are those of its row: flucut_dir, posthoc_dir,
irma_dir, irma_untrimmed_dir and log_dir. The site table and the
whole-genome tables are in site/ and consensus/ of the directory that
holds flucut_dir.
"""

import functools
import os

from Bio.Seq import Seq

from studylib import settings as study_settings
from studylib.dataset import Dataset, DatasetError

STEP_LOGS = {"flucut": "flucut", "IRMA wo flucut": "irma_no_flucut",
             "IRMA with flucut": "irma_flucut", "post-hoc": "posthoc",
             "site analysis": "ha_site", "whole genome": "consensus_changes"}


@functools.cache
def dataset():
  return Dataset(os.environ["DATASET"])


@functools.cache
def settings():
  return study_settings.load(os.environ["SETTINGS"])


def repository():
  return os.environ["REPO"]


def site_spec():
  """pipeline.site of the dataset: what residue is read"""
  spec = (dataset().meta.get("pipeline") or {}).get("site")
  if not spec:
    raise ValueError("the dataset gives no pipeline.site")
  return spec


def codons():
  """(the codon the template carries, the codon the primer writes) at
  the site, the two codons pipeline.site counts apart"""
  spec = site_spec()
  primed = spec["primed_codon"]
  return [c for c in spec["codons"] if c != primed][0], primed


def residues():
  """(the residue the template carries, the residue the primer writes)
  at the site"""
  return tuple(str(Seq(c).translate()) for c in codons())


def sample_dir(row):
  """the directory of a sample's outputs (that of its flucut_dir)"""
  return os.path.dirname(row["flucut_dir"])


def site_table_path(row):
  gene = site_spec()["gene"].lower()
  return os.path.join(sample_dir(row), "site", f"{gene}_site.tsv")


def consensus_dir(row):
  return os.path.join(sample_dir(row), "consensus")


def posthoc_summary_path(row):
  return os.path.join(row["posthoc_dir"], "posthoc_summary.json")


def flucut_summary_path(row):
  return os.path.join(row["flucut_dir"], "flucut_summary.json")


def log_path(row, step):
  return os.path.join(row["log_dir"], f"{STEP_LOGS[step]}.log")


def logs_root(row):
  """the directory of the logs of every sample: log_dir without the
  sample's own folders"""
  return row["log_dir"][:-len(row["sample"])].rstrip("/")


def resource(name, required=False):
  """a resource of the dataset, absolute; None where it is not given"""
  try:
    return dataset().get(f"resources.{name}")
  except DatasetError:
    if required:
      raise
    return None
