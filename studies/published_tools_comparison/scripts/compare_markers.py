#!/usr/bin/env python3
"""flucut's marker calls against FluMut and Nextclade at the same position.

Usage: compare_markers.py <settings.yaml> <work dir> <results dir>
                          [--consensus-markers <consensus_markers.tsv>]

Reads <results dir>/flucut_marker_calls.tsv (collect_inputs.py) and the
tools' tables in <work dir>/flumut and <work dir>/nextclade. flucut is
read in two ways: its call from the reads (reported with a verdict of the
settings) and, given the table of flucut's reader applied to the IRMA
consensus (dataset resource consensus_markers), its call on the same
consensus the tools read. Writes into <results dir>:

  marker_residues.tsv     per sample and marker: flucut's two readings and
                          the residues FluMut and Nextclade read
  marker_comparison.tsv   per tool, marker, flucut reading and sample:
                          agree, disagree, only_flucut, only_tool or
                          neither, and whether the tool warns of a
                          frameshift before the position
  differences.tsv         the rows of marker_comparison.tsv that are not
                          agree or neither
  agreement.tsv           the counts of each category, for all samples and
                          for those with and without such a warning
"""

import argparse
import os
import re

from study_common import (counts, load_settings, read_rows, sample_key,
                    write_rows)
import tool_readings as tr

BAD = set("?-X*")
CATEGORIES = ["agree", "disagree", "only_flucut", "only_tool", "neither"]
SUBSETS = ["all", "no_frameshift", "frameshift"]
COMPARISON_FIELDS = ["tool", "marker", "flucut_source", "sample",
                     "flucut_value", "flucut_verdict", "tool_value",
                     "frameshift_before", "category"]
RESIDUE_FIELDS = ["sample", "marker", "flucut_reads_value",
                  "flucut_reads_verdict", "flucut_consensus_value",
                  "flucut_consensus_status", "flumut", "nextclade"]
AGREEMENT_FIELDS = ["label", "tool", "marker", "flucut_source", "subset",
                    *CATEGORIES, "tool_no_result", "too_few_reads",
                    "compared", "percent_agree"]


def classify(flucut_ok, flucut_value, tool_values):
  """the category of one flucut reading against the residues of a tool
  (one string per position, '?' where it has none)"""
  tool_ok = not any(set(v) & BAD for v in tool_values)
  if flucut_ok and tool_ok:
    same = len(flucut_value) == len(tool_values) and all(
        a in v for a, v in zip(flucut_value, tool_values))
    return "agree" if same else "disagree"
  if flucut_ok:
    return "only_flucut"
  return "only_tool" if tool_ok else "neither"


def show(values):
  return "".join(v if len(v) == 1 else "[" + v + "]" for v in values)


def consensus_ok(row, settings):
  value = row.get("value_after", "")
  return (row.get("status_after") == settings["consensus"]["status"]
          and value != "" and not re.search(r"[X\[]", value))


def flucut_readings(call, consensus, settings):
  """[(source, value, verdict, read)] of one marker call: from the reads,
  and from the consensus when its table is given"""
  reported = call["verdict"] in settings["reported_verdicts"]
  out = [("reads", call["value"], call["verdict"],
          reported and call["value"] != "")]
  if consensus is not None:
    row = consensus.get((call["sample"], call["marker"]), {})
    out.append(("consensus", row.get("value_after", ""),
                row.get("status_after", ""), consensus_ok(row, settings)))
  return out


def flumut_values(config, key, tables):
  """(residues, frameshift start positions, protein, first position)"""
  places = [p.split(":") for p in config["flumut"]]
  values = [tables["flumut"].get((key, p, int(n)), "?") for p, n in places]
  protein, first = places[0][0], int(places[0][1])
  starts = tables["flumut_shift"].get((key, protein), [])
  return values, starts, first


def nextclade_values(config, key, tables):
  seq = tables["nextclade_seq"].get(key)
  if seq is None:
    return None, [], 0
  c = config["nextclade"]
  values = [seq[i - 1] if i <= len(seq) else "?" for i in c["residues"]]
  starts = tr.nextclade_frameshifts(tables["nextclade"][key], c["gene"])
  return values, starts, c["residues"][0]


def tool_reading(tool, config, key, tables):
  """(residues or None, frameshift start positions, first residue)"""
  if tool == "FluMut" and "flumut" in config:
    return flumut_values(config, key, tables)
  if tool == "Nextclade" and "nextclade" in config:
    return nextclade_values(config, key, tables)
  return False, [], 0


def frameshift_before(starts, position, margin):
  return int(any(s <= 3 * position + margin for s in starts))


def compare_call(call, settings, tables, consensus):
  """the comparison rows and the residues row of one marker call"""
  config = settings["markers"][call["marker"]]
  key = sample_key(call["sample"])
  rows, found = [], {}
  readings = flucut_readings(call, consensus, settings)
  for tool in ("FluMut", "Nextclade"):
    values, starts, first = tool_reading(tool, config, key, tables)
    if values is False:
      continue
    found[tool] = "" if values is None else show(values)
    for source, value, verdict, read in readings:
      row = {"tool": tool, "marker": call["marker"],
             "flucut_source": source, "sample": call["sample"],
             "flucut_value": value, "flucut_verdict": verdict,
             "tool_value": found[tool], "frameshift_before": ""}
      if values is None:
        row["category"] = "tool_no_result"
      else:
        row["frameshift_before"] = frameshift_before(
            starts, first, settings["frameshift_margin_nt"])
        row["category"] = classify(read, value, values)
      rows.append(row)
  return rows, residues_row(call, readings, found)


def residues_row(call, readings, found):
  row = {"sample": call["sample"], "marker": call["marker"],
         "flucut_reads_value": call["value"],
         "flucut_reads_verdict": call["verdict"],
         "flumut": found.get("FluMut", ""),
         "nextclade": found.get("Nextclade", "")}
  for source, value, verdict, _ in readings[1:]:
    row["flucut_consensus_value"] = value
    row["flucut_consensus_status"] = verdict
  return row


def agreement_rows(comparison, settings):
  """the counts of each category by tool, marker, flucut reading and
  subset of the samples"""
  too_few = settings["too_few_reads"]
  groups = {}
  for r in comparison:
    groups.setdefault((r["tool"], r["marker"], r["flucut_source"]),
                      []).append(r)
  out = []
  for (tool, marker, source), rows in sorted(groups.items()):
    for subset in SUBSETS:
      chosen = [r for r in rows if subset == "all" or
                r["frameshift_before"] == (subset == "frameshift")]
      n = {c: sum(r["category"] == c for r in chosen) for c in CATEGORIES}
      compared = n["agree"] + n["disagree"]
      out.append({
          "label": f"{tool} {marker} ({source})", "tool": tool,
          "marker": marker, "flucut_source": source, "subset": subset,
          **n,
          "tool_no_result": sum(r["category"] == "tool_no_result"
                                for r in chosen),
          "too_few_reads": sum(
              r["category"] in ("only_tool", "neither") and
              r["flucut_source"] == "reads" and
              r["flucut_verdict"] == too_few for r in chosen),
          "compared": compared,
          "percent_agree": "%.1f" % (100 * n["agree"] / compared)
          if compared else ""})
  return out


def load_tables(settings, work):
  flumut = os.path.join(work, "flumut")
  nextclade = os.path.join(work, "nextclade")
  gene = next((m["nextclade"]["gene"] for m in settings["markers"].values()
               if "nextclade" in m), "HA")
  return {
      "flumut": tr.flumut_residues(os.path.join(flumut, "positions.tsv")),
      "flumut_shift": tr.flumut_checks(os.path.join(flumut, "checks.tsv"),
                                       "FrameshiftCheck"),
      "nextclade": tr.nextclade_table(
          os.path.join(nextclade, "nextclade.tsv")),
      "nextclade_seq": tr.nextclade_translations(
          os.path.join(nextclade, f"nextclade.cds_{gene}.translation.fasta"),
          gene)}


def read_consensus(path, pair):
  if not path:
    return None
  return {(r["sample_id"], r["marker"]): r for r in read_rows(path)
          if r["pair"] == pair}


def main():
  p = argparse.ArgumentParser(description=__doc__.split("\n")[0])
  p.add_argument("settings")
  p.add_argument("work")
  p.add_argument("results")
  p.add_argument("--consensus-markers", default="")
  a = p.parse_args()
  settings = load_settings(a.settings)
  tables = load_tables(settings, a.work)
  consensus = read_consensus(a.consensus_markers,
                             settings["consensus"]["pair"])
  calls = read_rows(os.path.join(a.results, "flucut_marker_calls.tsv"))
  comparison, residues = [], []
  for call in calls:
    if call["marker"] in settings["markers"]:
      rows, residue = compare_call(call, settings, tables, consensus)
      comparison += rows
      residues.append(residue)
  out = lambda name: os.path.join(a.results, name)
  write_rows(out("marker_residues.tsv"), RESIDUE_FIELDS, residues)
  write_rows(out("marker_comparison.tsv"), COMPARISON_FIELDS, comparison)
  write_rows(out("differences.tsv"), COMPARISON_FIELDS,
             [r for r in comparison
              if r["category"] not in ("agree", "neither")])
  agreement = agreement_rows(comparison, settings)
  write_rows(out("agreement.tsv"), AGREEMENT_FIELDS, agreement)
  print(counts(comparison, ["category"]))


if __name__ == "__main__":
  main()
