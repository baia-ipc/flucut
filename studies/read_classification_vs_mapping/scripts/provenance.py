#!/usr/bin/env python3
"""
What the stored outputs read here were made with: the builds of flucut
and the mapping check behind them, the reference sets, the settings of the
mapping, and the seed of the bootstrap. (The machine, the environment
and the commit of this run are in run_info/ of the output directory.)

Usage:
    provenance.py <results_dir> <builtin_references.fasta>

Writes provenance.tsv (item, value, source).
"""

import hashlib
import sys
from collections import Counter

from end_call_tables import REPLICATES, SEED
from summaries import load_summaries
from studylib.tables import read_frame


def sha256(path: str) -> str:
  with open(path, "rb") as handle:
    return hashlib.sha256(handle.read()).hexdigest()


def main(results: str, builtin: str) -> None:
  rows = []
  add = lambda item, value, source: rows.append((item, str(value), source))
  samples = read_frame(f"{results}/samples.tsv", empty_is_missing=True)
  add("flucut build of the reads on disk",
      dict(sorted(Counter(samples.flucut_build_on_disk).items())),
      "samples.tsv")
  add("classifier build of the summaries",
      dict(sorted(Counter(samples.classifier_build).items())), "samples.tsv")
  refs, settings, written = Counter(), Counter(), []
  for _, s in load_summaries():
    refs[s["inputs"]["references"]] += 1
    settings[(s["settings"]["terminal_window"],
              s["settings"]["max_errors"])] += 1
    written.append(s["updated"])
  for path, n in sorted(refs.items()):
    add("reference set", f"{path} ({n} samples), sha256 "
        f"{sha256(path)}", "classifier_summary.json, inputs")
  add("flucut's current built-in references (missed sites only)",
      f"{builtin}, sha256 {sha256(builtin)}", "missed_sites.py")
  add("mapping terminal window and most primer errors",
      dict(sorted(settings.items())), "classifier_summary.json, settings")
  add("summaries written", f"{min(written)} to {max(written)}",
      "classifier_summary.json, updated")
  add("bootstrap", f"seed {SEED}, {REPLICATES} replicates, runs resampled",
      "scripts/end_call_tables.py")
  with open(f"{results}/provenance.tsv", "w") as handle:
    handle.write("item\tvalue\tsource\n")
    for row in rows:
      handle.write("\t".join(row) + "\n")
  print(f"provenance written to {results}/provenance.tsv")


if __name__ == "__main__":
  if len(sys.argv) != 3:
    sys.exit(__doc__)
  main(*sys.argv[1:])
