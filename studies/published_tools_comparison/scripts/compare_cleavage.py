#!/usr/bin/env python3
"""The haemagglutinin cleavage site: flucut against the avian-flu script
of Nextstrain and against Nextclade.

Usage: compare_cleavage.py <settings.yaml> <work dir> <results dir>
                           [--consensus-markers <consensus_markers.tsv>]

flucut reads the site from the reads (reads_as: multibasic or monobasic,
with a verdict). The script calls a furin site present, absent or missing
data on the haemagglutinin consensus aligned to a reference (<work
dir>/cleavage/aligned_*.json), and on the unaligned consensus
(raw_*.json) as a check of the alignment. Nextclade's polybasic flag is
set when its H5 dataset finds a polybasic site. Writes into <results dir>:

  cleavage_comparison.tsv   per sample: the calls of each
  cleavage_tally.tsv        the samples by the calls of two of them
"""

import argparse
import json
import os

from study_common import load_settings, read_rows, sample_key, write_rows
from compare_markers import read_consensus
import tool_readings as tr

COMPARISON_FIELDS = [
    "sample", "flucut_motif", "flucut_reads_as", "flucut_verdict",
    "flucut_reads", "flucut_support", "flucut_on_consensus",
    "script_aligned_site", "script_aligned_call", "script_unaligned_site",
    "script_unaligned_call", "nextclade_motif", "nextclade_polybasic"]
TALLY_FIELDS = ["comparison", "first", "second", "label", "samples"]
# name of a comparison: the two columns of the comparison table
COMPARISONS = {
    "flucut_vs_script": ("flucut_reads_as", "script_aligned_call"),
    "flucut_verdict_vs_script": ("flucut_reads_as_verdict",
                                 "script_aligned_call"),
    "flucut_vs_nextclade": ("flucut_reads_as", "nextclade_polybasic"),
    "script_vs_nextclade": ("script_aligned_call", "nextclade_polybasic"),
    "script_aligned_vs_unaligned": ("script_aligned_call",
                                    "script_unaligned_call")}


def script_calls(work, kind):
  """({key: furin call}, {key: site}) of the script's two tables"""
  folder = os.path.join(work, "cleavage")
  out = []
  for name, field in ((f"{kind}_furin.json", "furin_cleavage_motif"),
                      (f"{kind}_seq.json", "cleavage_site_sequence")):
    with open(os.path.join(folder, name)) as f:
      nodes = json.load(f)["nodes"]
    out.append({k[:-3] if k.endswith("_HA") else k: v[field]
                for k, v in nodes.items()})
  return out


def nextclade_calls(row):
  if row is None:
    return "no result", "no result"
  motif = row["cleavage_site"].split(":")[-1]
  return motif, "yes" if row["polybasic_cleavage_site"] else "no"


def comparison_row(call, scripts, nextclade, consensus, marker):
  key = sample_key(call["sample"])
  (aligned_call, aligned_site), (raw_call, raw_site) = scripts
  motif, polybasic = nextclade_calls(nextclade.get(key))
  row = {"sample": call["sample"], "flucut_motif": call["protein"],
         "flucut_reads_as": call["reads_as"] or "no call",
         "flucut_verdict": call["verdict"] or "-",
         "flucut_reads": call["reads"], "flucut_support": call["support"],
         "script_aligned_call": aligned_call.get(key, "no result"),
         "script_aligned_site": aligned_site.get(key, ""),
         "script_unaligned_call": raw_call.get(key, "no result"),
         "script_unaligned_site": raw_site.get(key, ""),
         "nextclade_motif": motif, "nextclade_polybasic": polybasic}
  if consensus is not None:
    row["flucut_on_consensus"] = consensus.get(
        (call["sample"], marker), {}).get("value_after", "")
  return row


def tally_rows(rows):
  """the samples by the calls of two of the columns, per comparison"""
  rows = [{**r, "flucut_reads_as_verdict":
           f"{r['flucut_reads_as']} ({r['flucut_verdict']})"} for r in rows]
  out = []
  for name, (first, second) in COMPARISONS.items():
    n = {}
    for row in rows:
      pair = (row[first], row[second])
      n[pair] = n.get(pair, 0) + 1
    out += [{"comparison": name, "first": x, "second": y,
             "label": f"{x} / {y}", "samples": count}
            for (x, y), count in sorted(n.items())]
  return out


def main():
  p = argparse.ArgumentParser(description=__doc__.split("\n")[0])
  p.add_argument("settings")
  p.add_argument("work")
  p.add_argument("results")
  p.add_argument("--consensus-markers", default="")
  a = p.parse_args()
  settings = load_settings(a.settings)
  scripts = [script_calls(a.work, k) for k in ("aligned", "raw")]
  nextclade = tr.nextclade_table(
      os.path.join(a.work, "nextclade", "nextclade.tsv"))
  consensus = read_consensus(a.consensus_markers,
                             settings["consensus"]["pair"])
  calls = read_rows(os.path.join(a.results, "flucut_cleavage_calls.tsv"))
  rows = [comparison_row(c, scripts, nextclade, consensus,
                         settings["cleavage"]["marker"]) for c in calls]
  write_rows(os.path.join(a.results, "cleavage_comparison.tsv"),
             COMPARISON_FIELDS, rows)
  write_rows(os.path.join(a.results, "cleavage_tally.tsv"), TALLY_FIELDS,
             tally_rows(rows))


if __name__ == "__main__":
  main()
