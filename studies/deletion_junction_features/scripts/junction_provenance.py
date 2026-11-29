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
import re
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


def posthoc_build(posthoc_dir: str) -> str:
  """The version of the mapping check and the flucut commit of its
  program path (as in .../flucut-<commit>/posthoc/flucut-posthoc, the
  program named in the stored summaries), from the summary."""
  with open(os.path.join(posthoc_dir, "posthoc_summary.json")) as f:
    d = json.load(f)
  m = re.search(r"flucut-([0-9a-f]{7,})/", d["command"])
  commit = f"flucut commit {m.group(1)}" if m else d["command"].split()[0]
  return f"flucut-posthoc {d['version']}, {commit}"


def main(samples: str, sites: str, recurrent: str, out: str) -> None:
  s = read_frame(samples, dtype=str)
  rows = [("samples", str(len(s)))]
  builds = Counter(posthoc_build(d) for d in s["posthoc_dir"])
  rows += [("posthoc_build", f"{b} (samples: {n})")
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
