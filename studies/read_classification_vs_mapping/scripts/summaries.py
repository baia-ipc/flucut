"""The samples of the dataset and their mapping summaries (the
classifier's summary with the comparison of flucut and the IRMA runs laid
over it), with the helpers shared by the table scripts.

The dataset file is the one in the environment variable DATASET (set by
run.sh). Each sample row has the keys of the dataset's samples.tsv, and
sample_id (the sample).
"""

import json
import os
import sys

from predictions_eval import summary as predictions_summary
from studylib.dataset import Dataset

ENDS = {"left": "5'", "right": "3'", "right_uni12": "3' (Uni12)"}

# categories of the mapping and of flucut, as the read origins of the
# flucut report (internally primed at the 5' and at the 3' end apart; the
# names of flucut's earlier outputs, internal+/-, are 5' ones)
MEASURED_ORIGIN = {"terminal+": "full", "terminal-": "full",
                   "internal+": "internal_5p", "internal-": "internal_5p",
                   "internal3": "internal_3p", "deletion": "deletion",
                   "noprimer_terminal": "other",
                   "noprimer_fragment": "other"}
FLUCUT_ORIGIN = {"terminal+": "full", "terminal-": "full",
                 "internal_5p+": "internal_5p", "internal_5p-": "internal_5p",
                 "internal_3p+": "internal_3p", "internal_3p-": "internal_3p",
                 "internal+": "internal_5p", "internal-": "internal_5p",
                 "deletion": "deletion", "no_primer": "other",
                 "not_located": "other"}
ORIGINS = ["full", "internal_5p", "internal_3p", "deletion", "other"]


def dataset() -> Dataset:
  return Dataset(os.environ["DATASET"])


def sample_rows() -> list[dict]:
  """The rows of the samples of the dataset, sorted by sample."""
  rows = []
  for row in dataset().samples:
    row = dict(row)
    row["sample_id"] = row["sample"]
    rows.append(row)
  return rows


def classifier_dir(row: dict) -> str:
  """The output of amplicon-classifier in the sample folder
  (classifier_summary.json, reads.tsv.gz)."""
  return os.path.join(row["processed_dir"], "classifier")


def _json(path: str) -> dict:
  with open(path) as handle:
    return json.load(handle)


def merged_summary(processed_dir: str) -> dict:
  """The summary of a sample: the classifier's, with the comparison of
  flucut (predictions_summary.json, merged by predictions_eval) and
  flucut's subtype and the IRMA runs (irma_summary.json, as the list
  `irma`) laid over it."""
  classified = _json(os.path.join(processed_dir, "classifier",
                                  "classifier_summary.json"))
  predictions = _json(os.path.join(processed_dir, "predictions",
                                   "predictions_summary.json"))
  s = predictions_summary.merge(classified, predictions)
  s["subtype"] = {**classified["subtype"], **predictions["subtype"]}
  s["inputs"] = {**classified["inputs"],
                 "flucut_reads": predictions["inputs"]["flucut_reads"]}
  path = os.path.join(processed_dir, "irma_comparison", "irma_summary.json")
  s["irma"] = _json(path)["runs"] if os.path.exists(path) else []
  return s


def load_summaries():
  """Yield (sample row, summary) for each sample that has one; a missing
  summary is reported and skipped."""
  for row in sample_rows():
    try:
      yield row, merged_summary(row["processed_dir"])
    except FileNotFoundError:
      print(f"no mapping summary: {row['sample_id']}", file=sys.stderr)


def ratio(part: float, total: float) -> float | None:
  return part / total if total else None


def label(row: dict) -> str:
  """The short name of a sample in tables and figures: the dataset's
  label column, else the sample."""
  return row.get("label") or row["sample_id"]


def chemistry(model: str | None) -> str:
  """Flow cell chemistry from the basecalling model in the read
  headers."""
  if not model:
    return "not recorded"
  if "r10" in model:
    return "R10"
  if "r9" in model:
    return "R9"
  return "not recorded"
