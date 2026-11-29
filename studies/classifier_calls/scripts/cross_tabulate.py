#!/usr/bin/env python3
"""The changed consensus positions of each sample beside its changed
classifier calls.

The dataset gives a table of the consensus positions that differ between
the two arms (resource consensus_changes: pair, sample_id, segment, gene,
markers, one row per position; `markers` names the markers whose
reported window holds the position) and, optionally, a table of flucut's
marker calls in each arm (resource consensus_markers: pair, sample_id,
marker, value_before, value_after, attention_changed, anchor_changed).
The `pair` of those tables is matched to a pair of the settings by its
`changes_pair`.

The samples are grouped two ways: by whether a changed position lies in
a marker's reported window; and, given the marker calls, by what became
of them (mutually exclusive, in this order): a reported residue differs
between two readable windows, a marker is readable in one arm only, only
a marker's anchor (the conserved peptide that locates it) changes, no
marker call changes. A value counts as read when at least one of its
residues is not masked (X).

Usage: cross_tabulate.py <calls dir> <tables dir> <pairs.tsv>
                         <consensus_changes.tsv> [consensus_markers.tsv]

Reads <tables dir>/differences.tsv (compare_arms.py) and writes there:

  crosstab_samples.tsv  per pair and sample: positions changed, in and
                        out of a marker window, the markers touched,
                        the marker calls changed, the classifier calls
                        changed
  crosstab_summary.tsv  the samples of each group, and how many change
                        each call
"""

import os
import sys

from call_tables import read_pairs, read_tsv, write_tsv

# the calls counted as a changed classifier report
CALLS = ["clade", "cleavage_site", "pathotype", "nextclade_qc",
         "vadr_pass_set", "vadr_fatal_set", "flumut_marker_list"]

SAMPLE_FIELDS = (["pair", "sample_key", "sample_id", "role",
                  "positions_changed", "positions_on_marker",
                  "positions_off_marker", "segments_changed",
                  "markers_touched", "marker_values_changed",
                  "marker_readability_changed", "marker_anchors_changed",
                  "marker_attention_changed", "markers_changed_names",
                  "calls_changed", "any_call_changed"]
                 + [f"changed_{c}" for c in CALLS])

POSITION_GROUPS = [
    ("no position changes", lambda r: not r["positions_changed"]),
    ("positions change, none in a marker",
     lambda r: r["positions_changed"] and not r["positions_on_marker"]),
    ("a position changes in a marker",
     lambda r: r["positions_on_marker"] > 0),
    ("all samples", lambda r: True)]

MARKER_GROUPS = [
    ("a reported residue differs",
     lambda r: r["marker_values_changed"] > 0),
    ("a marker is readable in one arm only",
     lambda r: not r["marker_values_changed"]
     and r["marker_readability_changed"] > 0),
    ("only a marker anchor is destroyed",
     lambda r: not r["marker_values_changed"]
     and not r["marker_readability_changed"]
     and r["marker_anchors_changed"] > 0),
    ("no marker call changes",
     lambda r: not r["marker_values_changed"]
     and not r["marker_readability_changed"]
     and not r["marker_anchors_changed"])]


def was_read(value):
  """whether a marker value was read: at least one residue not masked"""
  return bool(value) and any(c != "X" for c in value)


def changed_positions(changes, pair_of):
  """{(pair, sample): positions changed, on a marker, markers, segments}"""
  out = {}
  for row in changes:
    pair = pair_of.get(row["pair"])
    if not pair:
      continue
    entry = out.setdefault((pair, row["sample_id"]), dict(
        changed=0, on_marker=0, markers=set(), segments=set()))
    entry["changed"] += 1
    entry["segments"].add(row["gene"] or row["segment"])
    names = [m for m in row["markers"].split(",") if m]
    if names:
      entry["on_marker"] += 1
      entry["markers"].update(names)
  return out


def marker_states(marker_calls, pair_of):
  """{(pair, sample): sets of markers changed, readable in one arm only,
  anchor changed, attention changed}"""
  out = {}
  for row in marker_calls:
    pair = pair_of.get(row["pair"])
    if not pair:
      continue
    entry = out.setdefault((pair, row["sample_id"]), dict(
        changed=set(), readable=set(), anchor=set(), attention=set()))
    before, after = row["value_before"], row["value_after"]
    if was_read(before) and was_read(after):
      if before != after:
        entry["changed"].add(row["marker"])
    elif was_read(before) or was_read(after):
      entry["readable"].add(row["marker"])
    if row.get("anchor_changed") == "yes":
      entry["anchor"].add(row["marker"])
    if row["attention_changed"] == "yes":
      entry["attention"].add(row["marker"])
  return out


def sample_rows(samples, first_arm, positions, states, changed_calls):
  rows = []
  for row in samples:
    if first_arm.get(row["pair"]) != row["arm"]:
      continue
    key = (row["pair"], row["sample_id"])
    entry = positions.get(key, dict(changed=0, on_marker=0, markers=set(),
                                    segments=set()))
    calls = changed_calls.get(key, set()) & set(CALLS)
    marks = states.get(key, dict(changed=set(), readable=set(),
                                 anchor=set(), attention=set()))
    rows.append(dict(
        pair=row["pair"], sample_key=row["sample_key"],
        sample_id=row["sample_id"], role=row["role"],
        positions_changed=entry["changed"],
        positions_on_marker=entry["on_marker"],
        positions_off_marker=entry["changed"] - entry["on_marker"],
        segments_changed=len(entry["segments"]),
        markers_touched=";".join(sorted(entry["markers"])),
        marker_values_changed=len(marks["changed"]),
        marker_readability_changed=len(marks["readable"]),
        marker_anchors_changed=len(marks["anchor"]),
        marker_attention_changed=len(marks["attention"]),
        markers_changed_names=";".join(sorted(marks["changed"])),
        calls_changed=";".join(sorted(calls)),
        any_call_changed="yes" if calls else "no",
        **{f"changed_{c}": "yes" if c in calls else "no" for c in CALLS}))
  return rows


def summary(rows, groups):
  out = []
  for pair in sorted({r["pair"] for r in rows}):
    here = [r for r in rows if r["pair"] == pair]
    for group, keep in groups:
      chosen = [r for r in here if keep(r)]
      row = dict(pair=pair, samples_group=group, samples=len(chosen),
                 any_call_changed=sum(r["any_call_changed"] == "yes"
                                      for r in chosen))
      for call in CALLS:
        row[call] = sum(r[f"changed_{call}"] == "yes" for r in chosen)
      out.append(row)
  return out


def main(calls_dir, tables_dir, pairs_path, changes_path,
         markers_path=None):
  pairs = read_pairs(pairs_path)
  pair_of = {p["changes_pair"]: p["pair"] for p in pairs
             if p["changes_pair"]}
  first_arm = {p["pair"]: p["arm_1"] for p in pairs if p["changes_pair"]}
  positions = changed_positions(read_tsv(changes_path), pair_of)
  marker_calls = read_tsv(markers_path) if markers_path else []
  states = marker_states(marker_calls, pair_of)
  changed_calls = {}
  for row in read_tsv(os.path.join(tables_dir, "differences.tsv")):
    changed_calls.setdefault((row["pair"], row["sample_id"]),
                             set()).add(row["call"])
  samples = read_tsv(os.path.join(calls_dir, "calls_sample.tsv"))
  rows = sample_rows(samples, first_arm, positions, states, changed_calls)
  write_tsv(os.path.join(tables_dir, "crosstab_samples.tsv"), SAMPLE_FIELDS,
            rows)
  counts = summary(rows, POSITION_GROUPS)
  if marker_calls:
    counts += summary(rows, MARKER_GROUPS)
  write_tsv(os.path.join(tables_dir, "crosstab_summary.tsv"),
            ["pair", "samples_group", "samples", "any_call_changed"] + CALLS,
            counts)
  for row in counts:
    print(f"{row['pair']:6s} {row['samples_group']:36s} "
          f"{row['samples']:4d} samples, {row['any_call_changed']:3d} with "
          f"a changed call", file=sys.stderr)


if __name__ == "__main__":
  main(*sys.argv[1:6])
