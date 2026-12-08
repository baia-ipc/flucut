#!/usr/bin/env python3
"""
The origin flucut gives each read end with each set, against the mapping.

Usage:
    end_tables.py <dataset.yaml> <work-dir> <out-dir> <scripts-dir> <threads>

For a dataset with mapping tables (`classifier_dir`, from
amplicon-classifier) and the runs of run.sh with their trimmed reads
(work/flucut/<set>/<sample>/). <scripts-dir> is the scripts/ of
read_classification_vs_mapping. For each set it

1. writes the end calls per sample (<out-dir>/<set>/end_calls/, by
   end_calls.py of that study: every amplicon end with flucut's call and
   the mapping's; a folder that is complete is not written again);
2. then writes, in <out-dir>:
   end_scores.tsv        TP, FP, FN, TN, TPR, FPR and precision of the
                         terminal and the internal calls, by end and
                         pooled ("both"), with 95% intervals from
                         resampling the sequencing runs;
   end_not_located.tsv   the ends without a call (not located) as a share
                         of all ends in the tables, of the paired ends and
                         of the ends the mapping classifies;
   end_reported.tsv      from the summaries: the ends flucut reports
                         unknown, of the ends it finds a primer at;
   end_differences.tsv   the ends the first set and each other set call
                         differently, with what the mapping says.
"""

import json
import os
import subprocess
import sys


import end_scores
import runs
from studylib.dataset import Dataset
from studylib.tables import read_frame

SUMMARY_HEADER = ["set", "samples", "ends_reported", "ends_unknown",
                  "unknown_of_reported"]


def sample_table(path, dataset, work, name):
  """The table end_calls.py reads: sample, flucut_dir, classifier_dir."""
  with open(path, "w") as out:
    out.write("sample\tflucut_dir\tclassifier_dir\n")
    for row in dataset.samples:
      folder = os.path.join(work, "flucut", name, row["sample"])
      out.write(f"{row['sample']}\t{folder}\t{row['classifier_dir']}\n")


def references_files(work, names):
  """The reference FASTA each set's summary names, as written there."""
  files = set()
  for name in names:
    for path in sorted(os.scandir(os.path.join(work, "flucut", name)),
                       key=lambda e: e.name):
      for root, _, found in os.walk(path.path):
        if "flucut_summary.json" in found:
          with open(os.path.join(root, "flucut_summary.json")) as handle:
            files.add(json.load(handle)["references"]["file"])
          break
      break
  return sorted(files)


def run_script(scripts, name, args, cwd=None):
  subprocess.run([sys.executable, os.path.join(scripts, name), *args],
                 check=True, cwd=cwd)


def load_tables(out, name, samples):
  tables = []
  for s in samples:
    path = os.path.join(out, name, "end_calls", s.replace("/", "__")
                        + ".ends.tsv.gz")
    if not os.path.exists(path):
      continue
    t = read_frame(path, empty_is_missing=True)
    tables.append((s, t))
  return tables


def summary_counts(work, name, samples):
  """Ends flucut reports and their unknown ones, from the summaries."""
  total = unknown = n = 0
  for s in samples:
    path = runs.summary_path(work, name, s)
    if not os.path.exists(path):
      continue
    with open(path) as handle:
      ends = (json.load(handle).get("all") or {}).get("ends") or {}
    for side in ("left", "right"):
      e = ends.get(side) or {}
      total += sum(e.values())
      unknown += e.get("unknown", 0)
    n += 1
  return [name, n, total, unknown, unknown / total if total else None]


def main(argv):
  if len(argv) != 5:
    sys.exit(__doc__)
  dataset_path, work, out, scripts, threads = argv
  dataset = Dataset(dataset_path)
  names = runs.set_names(work)
  samples = [r["sample"] for r in dataset.samples]
  run_of = {r["sample"]: r.get("run") or r["sample"]
            for r in dataset.samples}
  os.makedirs(out, exist_ok=True)
  refs = os.path.join(out, "flucut_references.tsv")
  run_script(scripts, "flucut_references.py",
             [os.path.join(os.environ["REPO"], "eval-tools",
                           "amplicon-classifier"), refs,
              *references_files(work, names)],
             cwd=os.environ["DATA_ROOT"])
  for name in names:
    listing = os.path.join(work, f"ends_{name}.tsv")
    sample_table(listing, dataset, work, name)
    calls = os.path.join(out, name, "end_calls")
    os.makedirs(calls, exist_ok=True)
    if not os.path.exists(os.path.join(calls, "consistency.tsv")):
      run_script(scripts, "end_calls.py",
                 ["-j", threads, "-t", listing, refs, calls], cwd=scripts)
  scores, not_located, summary = [], [], []
  for name in names:
    found = load_tables(out, name, samples)
    tables = [t for _, t in found]
    run_names = [run_of[s] for s, _ in found]
    scores += end_scores.score_rows(name, tables, run_names)
    not_located += end_scores.call_rows(name, tables)
    summary.append(summary_counts(work, name, samples))
  runs.write_table(os.path.join(out, "end_scores.tsv"),
                   end_scores.SCORE_HEADER, scores)
  runs.write_table(os.path.join(out, "end_not_located.tsv"),
                   end_scores.CALL_HEADER, not_located)
  runs.write_table(os.path.join(out, "end_reported.tsv"), SUMMARY_HEADER,
                   summary)
  differences(dataset, work, out, names, threads)


def differences(dataset, work, out, names, threads):
  first, rows = names[0], []
  for other in names[1:]:
    listing = os.path.join(work, f"ends_{first}_{other}.tsv")
    with open(listing, "w") as handle:
      handle.write(f"sample\tclassifier_dir\tflucut_dir_{first}\t"
                   f"flucut_dir_{other}\n")
      for r in dataset.samples:
        handle.write("\t".join([r["sample"], r["classifier_dir"],
                                os.path.join(work, "flucut", first,
                                             r["sample"]),
                                os.path.join(work, "flucut", other,
                                             r["sample"])]) + "\n")
    table = os.path.join(out, f"end_differences_{first}_{other}.tsv.gz")
    if not os.path.exists(table):
      run_script(os.path.dirname(os.path.abspath(__file__)),
                 "end_differences.py",
                 [listing, first, other, table, threads])
    rows += end_scores.difference_rows(
        read_frame(table, empty_is_missing=True), first, other)
  runs.write_table(os.path.join(out, "end_differences.tsv"),
                   end_scores.DIFF_HEADER, rows)


if __name__ == "__main__":
  main(sys.argv[1:])
