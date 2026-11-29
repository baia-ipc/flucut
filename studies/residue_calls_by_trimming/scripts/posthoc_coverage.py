"""HA coverage from posthoc_summary.json of flucut-posthoc.

For each position of the HA reference chosen by the post-hoc analysis:
the depth measured by mapping every read, the depth flucut predicts
without mapping, both split by read origin, and the depth reported by
each IRMA run (with and without flucut).
"""

import json
import os

import numpy as np
import pandas as pd

import study_context as ctx

# read origins of the post-hoc coverage, grouped as in flucut's classes
MEASURED = {"terminal": ["terminal+", "terminal-"],
            "internal": ["internal+", "internal-", "internal3"],
            "deletion": ["deletion"],
            "other": ["noprimer_terminal", "noprimer_fragment"]}
PREDICTED = {"terminal": ["terminal+", "terminal-"],
             "internal": ["internal+", "internal-"],
             "deletion": ["deletion"],
             "other": ["no_primer", "unmapped_probe"]}


def _load(row: dict) -> dict | None:
  path = ctx.posthoc_summary_path(row)
  if not os.path.exists(path):
    return None
  with open(path) as handle:
    return json.load(handle)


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
      values = _sum(block.get(part, {}), keys, length)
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
    as computed by flucut-posthoc."""
  rows = []
  for sid in sample_ids:
    summary = _load(outputs[sid])
    ref = ha_reference(summary) if summary else None
    if ref is None:
      continue
    agreement = summary["coverage"][ref].get("agreement", {})
    rows.append({"sample_id": sid, "reference": ref} | agreement)
  return pd.DataFrame(rows)
