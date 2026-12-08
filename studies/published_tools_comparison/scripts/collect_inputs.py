#!/usr/bin/env python3
"""The input of the tools, and flucut's calls, of every sample.

Usage: collect_inputs.py <rows.tsv> <settings.yaml> <work dir> <results dir>

<rows.tsv> has, without a header, one row per sample: the sample, the
folder of flucut's output (with flucut_summary.json) and the folder of the
IRMA run. Writes

  <work dir>/all_consensus.fasta   the amended consensus of every segment
                                   (header <sample key>_<segment>, the form
                                   FluMut reads)
  <work dir>/ha_consensus.fasta    the same, haemagglutinin only
  <results dir>/samples.tsv        per sample: key, flucut's subtype and the
                                   segments the IRMA run has
  <results dir>/flucut_marker_calls.tsv, flucut_cleavage_calls.tsv
                                   flucut's calls, one row per sample and
                                   marker, and per sample
"""

import csv
import glob
import json
import os
import sys

from study_common import load_settings, sample_key, write_rows

MARKER_FIELDS = ["sample", "marker", "value", "verdict", "reads", "support",
                 "attention", "reference_value"]
CLEAVAGE_FIELDS = ["sample", "motif", "protein", "reads_as", "verdict",
                   "reads", "support", "multibasic_share", "basic_residues",
                   "reference_site", "disagrees_with_reference"]
SAMPLE_FIELDS = ["sample", "key", "flucut_subtype", "flucut_ha", "flucut_na",
                 "segments", "missing"]


def consensus_sequence(irma_dir, number):
  """the amended consensus of segment <number>, or None"""
  pattern = os.path.join(irma_dir, "amended_consensus", f"*_{number}.fa")
  found = sorted(glob.glob(pattern))
  if not found:
    return None
  with open(found[0]) as f:
    return "".join(x.strip() for x in f if not x.startswith(">"))


def flucut_group(folder):
  """the first group (read file) of flucut_summary.json"""
  with open(os.path.join(folder, "flucut_summary.json")) as f:
    return json.load(f)["groups"][0]


def marker_rows(sample, group):
  return [{"sample": sample, "marker": m["name"], "value": m.get("value", ""),
           "verdict": m["verdict"], "reads": m["reads"],
           "support": m.get("support", ""),
           "attention": m.get("attention", ""),
           "reference_value": m.get("reference_value", "")}
          for m in group["markers"]]


def cleavage_row(sample, group):
  site = group.get("cleavage_site") or {}
  row = {k: site.get(k, "") for k in CLEAVAGE_FIELDS[1:]}
  return {"sample": sample, **row}


def sample_row(sample, group, found):
  s = group["sample"]
  reads = s.get("subtype_reads") or {}
  missing = [n for n, seq in found.items() if seq is None]
  return {"sample": sample, "key": sample_key(sample),
          "flucut_subtype": s["subtype"],
          "flucut_ha": (reads.get("ha") or {}).get("leading", ""),
          "flucut_na": (reads.get("na") or {}).get("leading", ""),
          "segments": len(found) - len(missing),
          "missing": ",".join(map(str, missing))}


def write_fasta(work, segments, samples):
  """all_consensus.fasta and ha_consensus.fasta from {sample: {n: seq}}"""
  with open(os.path.join(work, "all_consensus.fasta"), "w") as every, \
       open(os.path.join(work, "ha_consensus.fasta"), "w") as ha:
    for sample, found in samples.items():
      for n, seq in found.items():
        if seq is None:
          continue
        record = f">{sample_key(sample)}_{segments[n]}\n{seq}\n"
        every.write(record)
        if segments[n] == "HA":
          ha.write(record)


def main(argv):
  rows_path, settings_path, work, results = argv
  segments = {int(n): s for n, s in
              load_settings(settings_path)["segments"].items()}
  keys, samples, markers, cleavage, table = set(), {}, [], [], []
  with open(rows_path, newline="") as f:
    rows = list(csv.reader(f, delimiter="\t"))
  for sample, flucut_dir, irma_dir in sorted(rows):
    if sample_key(sample) in keys:
      sys.exit(f"{sample}: another sample has the same key")
    keys.add(sample_key(sample))
    group = flucut_group(flucut_dir)
    found = {n: consensus_sequence(irma_dir, n) for n in segments}
    samples[sample] = found
    markers += marker_rows(sample, group)
    cleavage.append(cleavage_row(sample, group))
    table.append(sample_row(sample, group, found))
  write_fasta(work, segments, samples)
  write_rows(os.path.join(results, "samples.tsv"), SAMPLE_FIELDS, table)
  write_rows(os.path.join(results, "flucut_marker_calls.tsv"),
             MARKER_FIELDS, markers)
  write_rows(os.path.join(results, "flucut_cleavage_calls.tsv"),
             CLEAVAGE_FIELDS, cleavage)
  print(f"{len(samples)} samples", file=sys.stderr)


if __name__ == "__main__":
  main(sys.argv[1:])
