"""HA coverage from the summaries of a sample folder: the classifier's
(the depth measured by mapping every read), the comparison of
predictions-eval (the depth flucut predicts without mapping, and its
agreement with the measured one) and the IRMA comparison (the depth of
each IRMA run, with and without flucut).

For each position of the HA reference chosen by the mapping: the
measured and the predicted depth split by read origin, and the depth of
each IRMA run.
"""

import json
import os

import numpy as np
import pandas as pd

import study_context as ctx
from predictions_eval import summary as predictions_summary

# read origins of the coverage, grouped as flucut's categories: the
# cover classes of the mapping (amplicon-classifier) and of flucut's
# prediction (which also draws reads placed on no segment, not_located)
MEASURED = {"terminal": ["terminal+", "terminal-"],
            "internal_5p": ["internal_5p+", "internal_5p-"],
            "internal_3p": ["internal_3p+", "internal_3p-"],
            "deletion": ["deletion"],
            "no_primer": ["no_primer"]}
PREDICTED = {"terminal": ["terminal+", "terminal-"],
             "internal_5p": ["internal_5p+", "internal_5p-"],
             "internal_3p": ["internal_3p+", "internal_3p-"],
             "deletion": ["deletion"],
             "no_primer": ["no_primer"],
             "fragment": ["not_located"]}


def _json(path: str) -> dict:
  with open(path) as handle:
    return json.load(handle)


def _load(row: dict) -> dict | None:
  """The summary of a sample: the classifier's with the comparison of
  flucut laid over it, and the depth of the IRMA runs in the coverage
  of each reference as `irma` (by label); None where the sample has no
  classifier summary."""
  path = ctx.classifier_summary_path(row)
  if not os.path.exists(path):
    return None
  summary = _json(path)
  compared = ctx.predictions_summary_path(row)
  if os.path.exists(compared):
    summary = predictions_summary.merge(summary, _json(compared))
  irma = ctx.irma_summary_path(row)
  runs = _json(irma)["runs"] if os.path.exists(irma) else []
  for run in runs:
    for ref, depth in run.get("depth", {}).items():
      if ref in summary["coverage"]:
        summary["coverage"][ref].setdefault("irma", {})[run["label"]] = depth
  return summary


def ha_reference(summary: dict) -> str | None:
  """The HA reference of the sample: the one most amplicons map to."""
  refs = [r for r in summary.get("references", [])
          if r.get("gene") == "HA" and r["name"] in summary["coverage"]]
  if not refs:
    return None
  return max(refs, key=lambda r: r.get("amplicons", 0))["name"]


def irma_label(name: str) -> str:
  return "flucut" if name.endswith("flucut_IRMA") else "no_flucut"


def _sum(block: dict, keys: list[str], length: int) -> np.ndarray:
  out = np.zeros(length)
  for key in keys:
    if key in block:
      out += np.asarray(block[key], dtype=float)
  return out


def sample_coverage(summary: dict, sid: str) -> pd.DataFrame | None:
  ref = ha_reference(summary)
  if ref is None:
    return None
  block = summary["coverage"][ref]
  length = len(next(iter(block["measured"].values())))
  table = {"sample_id": sid, "reference": ref,
           "position": np.arange(1, length + 1)}
  for prefix, groups, part in [("measured", MEASURED, "measured"),
                               ("predicted", PREDICTED, "predicted")]:
    total = np.zeros(length)
    for group, keys in groups.items():
      values = _sum(block.get(part) or {}, keys, length)
      table[f"{prefix}_{group}"] = values
      total += values
    table[f"{prefix}_total"] = total
  for name, depth in block.get("irma", {}).items():
    values = np.asarray(depth, dtype=float)
    values[values < 0] = np.nan     # no consensus at this position
    table[f"irma_{irma_label(name)}"] = values
  return pd.DataFrame(table)


def ha_coverage(sample_ids: list[str], outputs: dict) -> pd.DataFrame:
  frames = []
  for sid in sample_ids:
    summary = _load(outputs[sid])
    if summary is not None:
      frame = sample_coverage(summary, sid)
      if frame is not None:
        frames.append(frame)
  return pd.concat(frames, ignore_index=True) if frames else \
      pd.DataFrame()


def coverage_agreement(sample_ids: list[str], outputs: dict
                       ) -> pd.DataFrame:
  """Agreement of flucut's predicted HA coverage with the measured one,
    as computed by predictions-eval."""
  rows = []
  for sid in sample_ids:
    summary = _load(outputs[sid])
    ref = ha_reference(summary) if summary else None
    if ref is None:
      continue
    agreement = summary["coverage"][ref].get("agreement") or {}
    rows.append({"sample_id": sid, "reference": ref} | agreement)
  return pd.DataFrame(rows)
