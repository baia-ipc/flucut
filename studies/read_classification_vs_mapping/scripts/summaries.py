"""The samples of the dataset and their mapping summaries
(posthoc_summary.json of flucut-posthoc), with the helpers shared by the
table scripts.

The dataset file is the one in the environment variable DATASET (set by
run.sh). Each sample row has the keys of the dataset's samples.tsv, and
sample_id (the sample).
"""

import json
import os

import pandas as pd

from studylib.dataset import Dataset

ENDS = {"left": "5'", "right": "3'"}

# categories of the mapping and of flucut, as the four read origins of
# the flucut report
MEASURED_ORIGIN = {"terminal+": "full", "terminal-": "full",
                   "internal+": "internal", "internal-": "internal",
                   "internal3": "internal", "deletion": "deletion",
                   "noprimer_terminal": "other",
                   "noprimer_fragment": "other"}
FLUCUT_ORIGIN = {"terminal+": "full", "terminal-": "full",
                 "internal+": "internal", "internal-": "internal",
                 "deletion": "deletion", "no_primer": "other",
                 "not_located": "other"}
ORIGINS = ["full", "internal", "deletion", "other"]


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


def summary_path(row: dict) -> str:
    return os.path.join(row["posthoc_dir"], "posthoc_summary.json")


def load_summaries():
    """Yield (sample row, mapping summary) for each sample that has a
    summary; a missing summary is reported and skipped."""
    for row in sample_rows():
        path = summary_path(row)
        if not os.path.exists(path):
            print(f"no mapping summary: {row['sample_id']}")
            continue
        with open(path) as handle:
            yield row, json.load(handle)


def read_table(path: str) -> pd.DataFrame:
    """A result table; only an empty field is a missing value (the gene
    name NA is not)."""
    return pd.read_csv(path, sep="\t", keep_default_na=False,
                       na_values=[""])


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
