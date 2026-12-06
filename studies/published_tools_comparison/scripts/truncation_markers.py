#!/usr/bin/env python3
"""The markers that report a truncation (NS1-tail, PB1-F2) against the
truncation check of FluMut: a stop codon in the translated consensus
before the end of the protein of its reference.

Usage: truncation_markers.py <settings.yaml> <work dir> <results dir>
                             [--consensus-markers <consensus_markers.tsv>]

Reads <results dir>/flucut_marker_calls.tsv and <work dir>/flumut/checks.tsv.
Writes into <results dir>:

  truncation_markers.tsv   per sample and marker: flucut's value, verdict
                           and reading (truncated or full), FluMut's stop
                           and frameshift in the protein
  truncation_summary.tsv   the samples by whether flucut reported the
                           marker, and the reading of flucut and of FluMut
"""

import argparse
import os

from study_common import load_settings, read_rows, sample_key, write_rows
from compare_markers import read_consensus
import tool_readings as tr

LONG_FIELDS = ["sample", "marker", "flucut_value", "flucut_verdict",
               "flucut_reading", "flucut_consensus_value", "flumut_stop",
               "flumut_reading", "flumut_frameshift", "same_length"]
SUMMARY_FIELDS = ["marker", "flucut_reported", "flucut_reading",
                  "flumut_reading", "same_length", "samples"]


def number(text):
  try:
    return int(text)
  except ValueError:
    return None


def flucut_reading(rule, call):
  """truncated or full, from flucut's value ('' when it has none)"""
  value = call["value"]
  if value == "":
    return ""
  if rule["rule"] == "tail":
    return "truncated" if len(value.rstrip("*")) < rule["min_tail"] \
        else "full"
  length, full = number(value), number(call["reference_value"])
  if length is None or full is None:
    return ""
  return "truncated" if length < full else "full"


def long_row(call, rule, stops, shifts, consensus):
  key, protein = sample_key(call["sample"]), rule["protein"]
  found = stops.get((key, protein), [])
  reading = flucut_reading(rule, call)
  fm = "truncated" if found else "full"
  row = {"sample": call["sample"], "marker": call["marker"],
         "flucut_value": call["value"], "flucut_verdict": call["verdict"],
         "flucut_reading": reading,
         "flumut_stop": ",".join(map(str, found)),
         "flumut_reading": fm,
         "flumut_frameshift": int((key, protein) in shifts),
         "same_length": ""}
  if consensus is not None:
    cons = consensus.get((call["sample"], call["marker"]), {})
    row["flucut_consensus_value"] = cons.get("value_after", "")
  length = number(call["value"])
  if rule["rule"] == "length" and found and reading == "truncated" \
      and length is not None:
    row["same_length"] = int(length == min(found) - 1)
  return row


def summary_rows(rows, settings):
  """the number of samples by marker, whether flucut reported it, and
  the two readings"""
  out = {}
  for r in rows:
    reported = int(r["flucut_verdict"] in settings["reported_verdicts"])
    key = (r["marker"], reported, r["flucut_reading"] if reported else "",
           r["flumut_reading"], r["same_length"] if reported else "")
    out[key] = out.get(key, 0) + 1
  return [dict(zip(SUMMARY_FIELDS, (*k, n))) for k, n in sorted(out.items())]


def main():
  p = argparse.ArgumentParser(description=__doc__.split("\n")[0])
  p.add_argument("settings")
  p.add_argument("work")
  p.add_argument("results")
  p.add_argument("--consensus-markers", default="")
  a = p.parse_args()
  settings = load_settings(a.settings)
  checks = os.path.join(a.work, "flumut", "checks.tsv")
  stops = tr.flumut_checks(checks, "TruncationCheck")
  shifts = tr.flumut_checks(checks, "FrameshiftCheck")
  consensus = read_consensus(a.consensus_markers,
                             settings["consensus"]["pair"])
  rules = settings["truncation_markers"]
  calls = read_rows(os.path.join(a.results, "flucut_marker_calls.tsv"))
  rows = [long_row(c, rules[c["marker"]], stops, shifts, consensus)
          for c in calls if c["marker"] in rules]
  write_rows(os.path.join(a.results, "truncation_markers.tsv"),
             LONG_FIELDS, rows)
  write_rows(os.path.join(a.results, "truncation_summary.tsv"),
             SUMMARY_FIELDS, summary_rows(rows, settings))


if __name__ == "__main__":
  main()
