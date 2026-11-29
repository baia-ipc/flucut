#!/usr/bin/env python3
"""What the stored inputs were made with: the builds of the mapping check
behind the per-read tables, the reference sets, and the checksums of the
site tables.

Usage: junction_provenance.py SAMPLES SITES RECURRENT_SITES OUT

SAMPLES is the sample table of junction_samples.py. Writes OUT
(item, value), with the builds counted over the samples.
"""
import hashlib
import json
import os
import sys
from collections import Counter

import pandas as pd

from studylib.tables import read_frame


def md5(path: str) -> str:
  h = hashlib.md5()
  with open(path, "rb") as f:
    for block in iter(lambda: f.read(1 << 20), b""):
      h.update(block)
  return h.hexdigest()


def classifier_build(classifier_dir: str) -> str:
  """The version of amplicon-classifier and the program path of its
  command, from the summary."""
  with open(os.path.join(classifier_dir, "classifier_summary.json")) as f:
    d = json.load(f)
  return f"amplicon-classifier {d['version']}, {d['command'].split()[0]}"


def main(samples: str, sites: str, recurrent: str, out: str) -> None:
  s = read_frame(samples, dtype=str)
  rows = [("samples", str(len(s)))]
  builds = Counter(classifier_build(d) for d in s["classifier_dir"])
  rows += [("classifier_build", f"{b} (samples: {n})")
           for b, n in sorted(builds.items())]
  for path in sorted(set(s["references"])):
    rows.append(("references", f"{path} md5 {md5(path)}"))
  for name, path in (("internal_sites", sites),
                     ("recurrent_sites", recurrent)):
    rows.append((name, f"{path} md5 {md5(path)}"))
  pd.DataFrame(rows, columns=["item", "value"]).to_csv(out, sep="\t",
                                                        index=False)


if __name__ == "__main__":
  if len(sys.argv) != 5:
    sys.exit(__doc__)
  main(*sys.argv[1:])
