#!/usr/bin/env python3
"""Each marker call of each flucut build against its truth, as one row.

Usage: score_calls.py <settings.yaml> <output dir> <build> ...

Reads, under <output dir>, the tables of published_tools_comparison
(tools/<build>/<dataset>/results/) for the datasets of
`consensus_truth`, and those of marker_calls_vs_genome
(genome/<build>/<dataset>/results/marker_calls.tsv) for `genome_truth`.
Writes to standard output one row per build, dataset, sample and marker:

  truth_source  flumut (the residue FluMut reads on the IRMA consensus;
                for NS1-tail and PB1-F2 its truncation check),
                cleavage_script (the script of Nextstrain, aligned: a
                furin site present is multibasic, absent monobasic),
                genome, or none (NA-stalk on the consensus datasets)
  truth         the value of the truth, empty where it has none
  value, verdict  flucut's call; firm: yes when the verdict is reported
  class         TP (firm, the value of the truth), FP (firm, another
                value), FN (the truth has a value, flucut no firm one),
                TN (neither), no_truth (a firm value, the truth none)
  frameshift    yes or no: the tool warns of a frameshift before the
                position (consensus datasets), - elsewhere

A marker flucut gives no row for in one build is taken as not called,
with the truth read for it in another build. The influenza B samples of
a consensus dataset (subtype B in <output dir>/datasets/<name>/
samples.tsv) form a dataset of their own (influenza_a in the name
becomes influenza_b, or _influenza_b is added), with the truth
source influenza_b: they carry none of these influenza A markers, so a
firm call is FP and no call TN. Their cleavage site, which influenza B
has as well (monobasic), is left out.
"""

import csv
import os
import sys

import yaml

FIELDS = ["build", "dataset", "truth_source", "sample", "marker", "truth",
          "value", "verdict", "firm", "class", "frameshift"]
CLEAVAGE = "cleavage-site"
SCRIPT_CALL = {"present": "multibasic", "absent": "monobasic"}


def read_table(path):
  with open(path, newline="") as f:
    return list(csv.DictReader(f, delimiter="\t"))


def classify(firm, value, truth, match=None):
  """TP, FP, FN, TN or no_truth; <match> overrides value == truth"""
  if firm and truth:
    same = (value == truth) if match is None else match
    return "TP" if same else "FP"
  if firm:
    return "no_truth"
  return "FN" if truth else "TN"


def call(build, dataset, source, sample, marker, truth, value, verdict,
         firm, frameshift, match=None):
  return {"build": build, "dataset": dataset, "truth_source": source,
          "sample": sample, "marker": marker, "truth": truth,
          "value": value, "verdict": verdict,
          "firm": "yes" if firm else "no",
          "class": classify(firm, value, truth, match),
          "frameshift": frameshift}


def residue_calls(build, dataset, results, reported):
  """the markers FluMut reads at one position (marker_comparison.tsv)"""
  out = []
  for r in read_table(os.path.join(results, "marker_comparison.tsv")):
    if r["tool"] != "FluMut" or r["flucut_source"] != "reads":
      continue
    firm = r["flucut_verdict"] in reported and r["flucut_value"] != ""
    category = r["category"]
    has_truth = category in ("agree", "disagree", "only_tool")
    truth = r["tool_value"] if has_truth else ""
    match = {"agree": True, "disagree": False}.get(category)
    out.append(call(build, dataset, "flumut", r["sample"], r["marker"],
                    truth, r["flucut_value"], r["flucut_verdict"], firm,
                    "yes" if r["frameshift_before"] == "1" else "no",
                    match))
  return out


def truncation_calls(build, dataset, results, reported):
  """NS1-tail and PB1-F2: truncated or full, against FluMut's check"""
  out = []
  for r in read_table(os.path.join(results, "truncation_markers.tsv")):
    firm = r["flucut_verdict"] in reported and r["flucut_value"] != ""
    value = r["flucut_reading"] if r["flucut_value"] != "" else ""
    out.append(call(build, dataset, "flumut", r["sample"], r["marker"],
                    r["flumut_reading"], value, r["flucut_verdict"], firm,
                    "yes" if r["flumut_frameshift"] == "1" else "no"))
  return out


def cleavage_calls(build, dataset, results, reported):
  out = []
  for r in read_table(os.path.join(results, "cleavage_comparison.tsv")):
    firm = r["flucut_verdict"] in reported and r["flucut_reads_as"] != ""
    truth = SCRIPT_CALL.get(r["script_aligned_call"], "")
    out.append(call(build, dataset, "cleavage_script", r["sample"],
                    CLEAVAGE, truth, r["flucut_reads_as"],
                    r["flucut_verdict"], firm, "-"))
  return out


def untested_calls(build, dataset, results, reported, markers):
  """the markers no tool reads (NA-stalk), with no truth"""
  out = []
  for r in read_table(os.path.join(results, "flucut_marker_calls.tsv")):
    if r["marker"] not in markers:
      continue
    firm = r["verdict"] in reported and r["value"] != ""
    out.append(call(build, dataset, "none", r["sample"], r["marker"], "",
                    r["value"], r["verdict"], firm, "-"))
  return out


def consensus_calls(build, dataset, results, reported):
  rows = (residue_calls(build, dataset, results, reported) +
          truncation_calls(build, dataset, results, reported) +
          cleavage_calls(build, dataset, results, reported))
  seen = {r["marker"] for r in rows}
  every = {r["marker"] for r in read_table(
      os.path.join(results, "flucut_marker_calls.tsv"))}
  return rows + untested_calls(build, dataset, results, reported,
                               every - seen)


def genome_calls(build, dataset, path, reported):
  out = []
  for r in read_table(path):
    firm = r["verdict"] in reported and r["called"] != ""
    truth = "" if r["outcome"] == "not placeable" else r["expected"]
    marker = CLEAVAGE if "cleavage" in r["marker"].lower() else r["marker"]
    match = {"correct": True, "wrong": False}.get(r["outcome"])
    out.append(call(build, dataset, "genome", r["sample"], marker, truth,
                    r["called"], r["verdict"], firm, "-", match))
  return out


def type_b_samples(out_dir, dataset):
  path = os.path.join(out_dir, "datasets", dataset, "samples.tsv")
  if not os.path.exists(path):
    return set()
  return {r["sample"] for r in read_table(path) if r.get("subtype") == "B"}


def as_type_b(row):
  """a call on an influenza B sample: any firm value is wrong"""
  firm = row["firm"] == "yes"
  dataset = row["dataset"]
  dataset = dataset.replace("influenza_a", "influenza_b") \
      if "influenza_a" in dataset else dataset + "_influenza_b"
  return {**row, "dataset": dataset,
          "truth_source": "influenza_b", "truth": "",
          "class": "FP" if firm else "TN", "frameshift": "-"}


def fill_missing(rows, builds):
  """a row, not called, for a marker of a sample that a build lacks"""
  keys, truth = {}, {}
  for r in rows:
    key = (r["dataset"], r["sample"], r["marker"])
    keys.setdefault(key, r)
    if r["truth"]:
      truth[key] = r["truth"]
  have = {(r["build"], r["dataset"], r["sample"], r["marker"])
          for r in rows}
  out = list(rows)
  for key, example in keys.items():
    for b in builds:
      if (b,) + key not in have:
        t = truth.get(key, "")
        out.append(call(b, key[0], example["truth_source"], key[1], key[2],
                        t, "", "", False, example["frameshift"]))
  return out


def main(argv):
  if len(argv) < 4:
    sys.exit(__doc__)
  with open(argv[1]) as f:
    settings = yaml.safe_load(f)
  out_dir, builds = argv[2], argv[3:]
  reported = set(settings["reported_verdicts"])
  rows = []
  for b in builds:
    for ds in settings["consensus_truth"]:
      results = os.path.join(out_dir, "tools", b, ds, "results")
      type_b = type_b_samples(out_dir, ds)
      rows += [as_type_b(r) if r["sample"] in type_b else r
               for r in consensus_calls(b, ds, results, reported)
               if not (r["sample"] in type_b and r["marker"] == CLEAVAGE)]
    for ds in settings["genome_truth"]:
      path = os.path.join(out_dir, "genome", b, ds, "results",
                          "marker_calls.tsv")
      rows += genome_calls(b, ds, path, reported)
  rows = fill_missing(rows, builds)
  rows.sort(key=lambda r: (r["dataset"], r["sample"], r["marker"],
                           builds.index(r["build"])))
  w = csv.DictWriter(sys.stdout, FIELDS, delimiter="\t",
                     lineterminator="\n")
  w.writeheader()
  w.writerows(rows)


if __name__ == "__main__":
  main(sys.argv)
