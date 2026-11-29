#!/usr/bin/env python3
"""The IRMA run of each arm of each pair, from the dataset and the
settings.

A pair is two dataset columns, each naming an IRMA run per sample (the
settings, `pairs`). Every sample of the dataset is in every pair; an arm
whose IRMA run is missing, or has no amended consensus, is listed with
an empty `irma` and left out of the comparison.

Each sample gets a short key, the initial of the pair and the rank of
the sample (t001, t002, ...): it names the sequences given to the
classifiers, which parse or shorten long names.

Usage: pair_arms.py <dataset.yaml> <settings.yaml> <arms.tsv> <pairs.tsv>

Writes <arms.tsv> (pair, sample_key, sample_id, run, barcode, role, arm,
irma; one row per pair, sample and arm) and <pairs.tsv> (pair, arm_1,
arm_2, column_1, column_2, title, changes_pair).
"""

import os
import sys

from call_tables import write_tsv
from studylib import settings as study_settings
from studylib.dataset import Dataset

ARM_FIELDS = ["pair", "sample_key", "sample_id", "run", "barcode", "role",
              "arm", "irma"]
PAIR_FIELDS = ["pair", "arm_1", "arm_2", "column_1", "column_2", "title",
               "changes_pair"]


def pairs_of(settings):
  """[pair rows] of the settings, in their order"""
  out = []
  for pair in settings.get("pairs") or []:
    arms = pair.get("arms") or []
    if len(arms) != 2:
      raise SystemExit(f"pair {pair.get('name')}: give two arms")
    out.append(dict(pair=pair["name"], arm_1=arms[0]["name"],
                    arm_2=arms[1]["name"], column_1=arms[0]["column"],
                    column_2=arms[1]["column"],
                    title=pair.get("title", pair["name"]),
                    changes_pair=pair.get("changes_pair", "")))
  if not out:
    raise SystemExit("the settings give no pair")
  names = [p["pair"] for p in out]
  if len(set(names)) != len(names):
    raise SystemExit("two pairs of the same name")
  return out


def irma_run(path):
  """<path> if it is an IRMA run with an amended consensus, else ''"""
  if path and os.path.isdir(os.path.join(path, "amended_consensus")):
    return path
  return ""


def arm_rows(pairs, samples):
  """[arm rows]: every sample in every pair, both arms"""
  rows = []
  for pair in pairs:
    for rank, sample in enumerate(samples, start=1):
      key = f"{pair['pair'][0]}{rank:03d}"
      for arm, column in ((pair["arm_1"], pair["column_1"]),
                          (pair["arm_2"], pair["column_2"])):
        rows.append(dict(pair=pair["pair"], sample_key=key,
                         sample_id=sample["sample"],
                         run=sample.get("run", ""),
                         barcode=sample.get("barcode", ""),
                         role=sample.get("role", ""), arm=arm,
                         irma=irma_run(sample.get(column, ""))))
  return rows


def main(dataset_path, settings_path, arms_path, pairs_path):
  dataset = Dataset(dataset_path)
  pairs = pairs_of(study_settings.load(settings_path))
  dataset.require([c for p in pairs for c in (p["column_1"],
                                               p["column_2"])])
  rows = arm_rows(pairs, dataset.samples)
  for row in rows:
    if not row["irma"]:
      print(f"no amended consensus: {row['pair']} {row['sample_id']} "
            f"{row['arm']}", file=sys.stderr)
  write_tsv(pairs_path, PAIR_FIELDS, pairs)
  write_tsv(arms_path, ARM_FIELDS,
            sorted(rows, key=lambda r: (r["pair"], r["sample_key"],
                                        r["arm"])))
  missing = sum(1 for r in rows if not r["irma"])
  print(f"{arms_path}: {len(pairs)} pairs of {len(dataset.samples)} "
        f"samples; {missing} arms without a consensus")


if __name__ == "__main__":
  main(*sys.argv[1:5])
