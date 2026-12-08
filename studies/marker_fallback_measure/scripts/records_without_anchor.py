#!/usr/bin/env python3
"""The references of a build without an anchor for a marker, and what
became of that marker in the samples that chose them.

Usage: records_without_anchor.py <output dir> <calls.tsv> <build> ...

Reads, for each build, <output dir>/results/anchors/<build>.log (the
messages of `flucut -D`, which name the reference FASTA and every
reference a marker is not read from), the descriptions of that FASTA,
and the reference chosen for each segment in the summaries of its runs
(sample.segments of flucut_summary.json). Writes to standard output one row per build, marker
and record without its anchor: its description, the samples that chose
it, and the classes of the marker's calls in those samples (from
<calls.tsv>, score_calls.py) as class:count.
Records of influenza B are left out (they hold no influenza A anchor).
"""

import csv
import glob
import json
import os
import re
import sys
from collections import Counter

MESSAGE = re.compile(r"The marker (\S+) is not read from the reference "
                     r"([^:]+): (.*)")
FASTA = re.compile(r"Opened reference FASTA (\S+) for reading")
# the influenza A markers (the cleavage site has no anchor of this kind)
MARKERS = {"PB2-627", "PB2-701", "PB1-F2", "PA-38", "HA-226-228", "NA-275",
           "NA-stalk", "M2-31", "NS1-tail"}


def without_anchor(path):
  """[(marker, record, why)] from the messages of flucut -D"""
  out = []
  with open(path) as f:
    for line in f:
      m = MESSAGE.search(line)
      if m:
        out.append(m.groups())
  return out


def chosen_records(out_dir, build):
  """{(dataset, sample): the references chosen for its segments}"""
  out = {}
  for kind in ("runs", "genome"):
    base = os.path.join(out_dir, kind, build)
    for path in glob.glob(os.path.join(base, "*", "work", "**",
                                       "flucut_summary.json"),
                          recursive=True):
      rel = os.path.relpath(path, base).split(os.sep)
      dataset = rel[0]
      inner = rel[rel.index("flucut") + 1:-1]
      if kind == "runs":
        inner = inner[1:]  # the reference set folder (builtin)
      with open(path) as f:
        groups = json.load(f).get("groups") or []
      if groups:
        segments = (groups[0].get("sample") or {}).get("segments") or []
        out[(dataset, "/".join(inner))] = {
            s.get("reference") for s in segments}
  return out


def descriptions(log):
  """{record: description} of the reference FASTA the log names"""
  path = None
  with open(log) as f:
    for line in f:
      m = FASTA.search(line)
      if m:
        path = m.group(1)
        break
  out = {}
  if path and os.path.exists(path):
    with open(path) as f:
      for line in f:
        if line.startswith(">"):
          name, _, text = line[1:].strip().partition(" ")
          out[name] = text
  return out


def main(argv):
  if len(argv) < 4:
    sys.exit(__doc__)
  out_dir, calls_path, builds = argv[1], argv[2], argv[3:]
  with open(calls_path, newline="") as f:
    calls = {(r["build"], r["sample"], r["marker"]): r["class"]
             for r in csv.DictReader(f, delimiter="\t")}
  w = csv.writer(sys.stdout, delimiter="\t", lineterminator="\n")
  w.writerow(["build", "marker", "record", "description", "samples",
              "classes"])
  for build in builds:
    log = os.path.join(out_dir, "results", "anchors", build + ".log")
    chosen = chosen_records(out_dir, build)
    names = descriptions(log)
    for marker, record, _ in sorted(without_anchor(log)):
      name = names.get(record, "")
      if "Influenza B" in name or marker not in MARKERS:
        continue
      samples = [s for (_, s), refs in chosen.items() if record in refs]
      classes = Counter(calls.get((build, s, marker), "-") for s in samples)
      w.writerow([build, marker, record, name, len(samples),
                  ",".join("%s:%d" % kv for kv in sorted(classes.items()))])


if __name__ == "__main__":
  main(sys.argv)
