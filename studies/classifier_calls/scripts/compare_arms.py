#!/usr/bin/env python3
"""The samples whose call differs between the two arms of a pair.

Usage: compare_arms.py <calls dir> <pairs.tsv> <out dir>

Reads the call tables of parse_calls.py and writes into <out dir>:

  summary_counts.tsv    per pair and call: samples compared (those the
                        tool applies to), samples it does not apply to
                        ("n/a" in both arms), samples whose call differs,
                        and which
  differences.tsv       one row per sample and call that differs, with
                        the value of each arm
  marker_changes.tsv    per pair and FluMut marker: the samples in which
                        it is found in one arm only
  alert_changes.tsv     per pair, segment and VADR alert: the same
  cleavage_changes.tsv  the samples whose HA cleavage site or pathotype
                        differs
"""

import os
import sys

from call_tables import arms_of, read_pairs, read_tsv, write_tsv

# the calls compared: column, tool, what it is, the separator of a call
# that is a set of values ("" for a single value)
CALLS = [("clade", "Nextclade", "clade", ""),
         ("cleavage_site", "Nextclade", "HA cleavage site", ""),
         ("pathotype", "Nextclade", "pathotype", ""),
         ("nextclade_qc", "Nextclade", "QC status", ""),
         ("vadr_pass_set", "VADR", "which segments pass", ","),
         ("vadr_fatal_set", "VADR", "which alerts fail a segment", ","),
         ("vadr_alert_set", "VADR", "which alerts are raised", ","),
         ("vadr_ha_group", "VADR", "HA subtype group", ""),
         ("flumut_marker_list", "FluMut", "marker list", "|")]

COUNT_FIELDS = ["pair", "arm_1", "arm_2", "tool", "call", "what", "samples",
                "not_applicable", "changed", "percent", "samples_changed"]
DIFFERENCE_FIELDS = ["pair", "sample_key", "sample_id", "run", "barcode",
                     "role", "tool", "call", "arm_1", "value_1", "arm_2",
                     "value_2", "only_in_1", "only_in_2"]
ITEM_FIELDS = ["pair", "arm_1", "arm_2", "item", "lost", "gained",
               "lost_samples", "gained_samples"]
CLEAVAGE_FIELDS = ["pair", "sample_key", "sample_id", "run", "barcode",
                   "call", "arm_1", "value_1", "arm_2", "value_2"]


def only(a, b, separator):
  """the items of a that are not in b; a single value (no separator) is
  itself if it differs from b"""
  if not separator:
    return a if a != b else ""
  left = {x for x in a.split(separator) if x}
  right = {x for x in b.split(separator) if x}
  return separator.join(sorted(left - right))


def segment_sets(segments):
  """{(pair, arm, key): (passing segments, alerts, failing alerts)}, the
  alerts as <segment>:<alert>"""
  sets = {}
  for row in segments:
    key = (row["pair"], row["arm"], row["sample_key"])
    passing, alerting, failing = sets.setdefault(key, (set(), set(), set()))
    if row["vadr"] == "PASS":
      passing.add(row["segment"])
    alerting.update(f"{row['segment']}:{a}"
                    for a in row["alerts"].split(",") if a)
    failing.update(f"{row['segment']}:{a}"
                   for a in row["fatal_alerts"].split(",") if a)
  return sets


def by_arm(samples, segments):
  """{(pair, arm, key): sample row}, with the VADR sets as calls"""
  sets = segment_sets(segments)
  out = {}
  for row in samples:
    key = (row["pair"], row["arm"], row["sample_key"])
    passing, alerting, failing = sets.get(key, ((), (), ()))
    row["vadr_pass_set"] = ",".join(sorted(passing))
    row["vadr_alert_set"] = ",".join(sorted(alerting))
    row["vadr_fatal_set"] = ",".join(sorted(failing))
    out[key] = row
  return out


def compare(samples, segments, pairs):
  """(differences, counts): every call of every pair"""
  calls = by_arm(samples, segments)
  differences, counts = [], []
  for pair, (first, second) in pairs.items():
    keys = sorted({r["sample_key"] for r in samples if r["pair"] == pair})
    for call, tool, title, separator in CALLS:
      changed, not_applicable = [], 0
      for key in keys:
        a = calls.get((pair, first, key))
        b = calls.get((pair, second, key))
        # "n/a" in both arms: the tool does not apply to the sample
        if a and b and a[call] == b[call] == "n/a":
          not_applicable += 1
          continue
        if not (a and b) or a[call] == b[call]:
          continue
        changed.append(key)
        differences.append(dict(
            pair=pair, sample_key=key, sample_id=a["sample_id"],
            run=a["run"], barcode=a["barcode"], role=a["role"], tool=tool,
            call=call, arm_1=first, value_1=a[call], arm_2=second,
            value_2=b[call], only_in_1=only(a[call], b[call], separator),
            only_in_2=only(b[call], a[call], separator)))
      counts.append(dict(
          pair=pair, arm_1=first, arm_2=second, tool=tool, call=call,
          what=title, samples=len(keys) - not_applicable,
          not_applicable=not_applicable, changed=len(changed),
          percent=round(100 * len(changed) / (len(keys) - not_applicable), 1)
          if len(keys) > not_applicable else 0.0,
          samples_changed=";".join(changed)))
  return differences, counts


def item_changes(rows, field, pairs):
  """per pair and item (marker or alert): the samples where it is found
  in one arm only"""
  present = {}
  for row in rows:
    present.setdefault((row["pair"], row[field]), {}).setdefault(
        row["arm"], set()).add(row["sample_key"])
  out = []
  for (pair, item), arms in sorted(present.items()):
    first, second = pairs[pair]
    lost = sorted(arms.get(first, set()) - arms.get(second, set()))
    gained = sorted(arms.get(second, set()) - arms.get(first, set()))
    if lost or gained:
      out.append(dict(pair=pair, arm_1=first, arm_2=second, item=item,
                      lost=len(lost), gained=len(gained),
                      lost_samples=";".join(lost),
                      gained_samples=";".join(gained)))
  return sorted(out, key=lambda r: (r["pair"], -(r["lost"] + r["gained"]),
                                    r["item"]))


def main(calls_dir, pairs_path, out_dir):
  pairs = arms_of(read_pairs(pairs_path))
  samples = read_tsv(os.path.join(calls_dir, "calls_sample.tsv"))
  segments = read_tsv(os.path.join(calls_dir, "calls_segment.tsv"))
  markers = read_tsv(os.path.join(calls_dir, "calls_markers.tsv"))
  os.makedirs(out_dir, exist_ok=True)
  differences, counts = compare(samples, segments, pairs)
  write_tsv(os.path.join(out_dir, "summary_counts.tsv"), COUNT_FIELDS,
            counts)
  write_tsv(os.path.join(out_dir, "differences.tsv"), DIFFERENCE_FIELDS,
            differences)
  write_tsv(os.path.join(out_dir, "marker_changes.tsv"), ITEM_FIELDS,
            item_changes(markers, "marker", pairs))
  alerts = [dict(pair=r["pair"], arm=r["arm"], sample_key=r["sample_key"],
                 item=f"{r['segment']}:{a}")
            for r in segments for a in r["alerts"].split(",") if a]
  write_tsv(os.path.join(out_dir, "alert_changes.tsv"), ITEM_FIELDS,
            item_changes(alerts, "item", pairs))
  write_tsv(os.path.join(out_dir, "cleavage_changes.tsv"), CLEAVAGE_FIELDS,
            [d for d in differences
             if d["call"] in ("cleavage_site", "pathotype")])
  for row in counts:
    if row["changed"]:
      print(f"{row['pair']:7s} {row['tool']:9s} {row['what']:28s} "
            f"{row['changed']:4d} / {row['samples']}", file=sys.stderr)


if __name__ == "__main__":
  main(*sys.argv[1:4])
