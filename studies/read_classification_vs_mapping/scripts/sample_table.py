#!/usr/bin/env python3
"""
One row per sample: what the sample is, which builds produced its
flucut output and mapping summary, and every agreement measure between
flucut and the mapping that is a single number per sample.

Usage:
    sample_table.py <out.tsv>
"""

import json
import os
import sys

import pandas as pd

from summaries import (CATEGORY_ORIGIN, ENDS, chemistry,
                       label, load_summaries, ratio)

NEAR = ("0", "1-2", "3-5", "6-20")


def build_of(command: str) -> str:
  """The build directory of the program of a command line (the part of
  its path named flucut-<commit>), else the program's path."""
  program = command.split()[0]
  parts = [p for p in program.split("/") if p.startswith("flucut-")]
  return parts[0] if parts else program


def flucut_build(flucut_dir: str, command: str) -> str:
  """The build that made the flucut output: from flucut_build.json, which
  sample-runner writes beside the summary, else from the command."""
  path = os.path.join(flucut_dir, "flucut_build.json")
  if os.path.exists(path):
    with open(path) as handle:
      return json.load(handle)["build"]
  return build_of(command)


def provenance(row: dict, s: dict) -> dict:
  """Builds, and whether the flucut summary on disk still holds the
  numbers the classification was compared with."""
  with open(os.path.join(row["flucut_dir"], "flucut_summary.json")) \
          as handle:
    on_disk = json.load(handle)
  embedded = s["flucut"]["summary"]
  same = all(embedded.get(key) == on_disk["all"].get(key) for key in
             ("reads", "ends", "short_complete", "written_by_category"))
  return {"classifier_build": build_of(s["command"]),
          "classifier_version": s["version"],
          "classifier_written": s["updated"],
          "flucut_build_on_disk":
              flucut_build(row["flucut_dir"], on_disk["command"]),
          "flucut_written": on_disk["updated"],
          "flucut_counts_same_as_compared": "yes" if same else "no",
          "error_rate_estimate":
              on_disk["settings"]["max_errors"].get("error_rate")}


def description(row: dict, s: dict) -> dict:
  f = s["flucut"]["summary"]
  reads, classes = s["reads"]["total"], s["reads"]["classes"]
  amplicons = s["amplicons"]
  left = s["ends"].get("left", {})
  primed = sum(sum(v.values()) for k, v in left.items() if k != "none")
  internal = sum(v.get("internal", 0) for k, v in left.items()
                 if k != "none")
  model = (f.get("sequencing") or {}).get("basecall_model")
  return {
      "chemistry": chemistry(model, row.get("chemistry", "")),
      "basecall_model": model or "",
      "reads_source": row.get("reads_source", ""),
      "subtype_flucut": s["subtype"]["flucut"],
      "subtype_mapping": s["subtype"]["measured"],
      "subtype_status": s["subtype"]["status"],
      "sample_state_flucut": f["sample"]["state"],
      "flags_flucut": ",".join(f["sample"]["flags"]),
      "reads": reads,
      "median_read_quality": f["read_quality"]["input"]["median"],
      "influenza_reads": classes.get("influenza", 0),
      "influenza_share": ratio(classes.get("influenza", 0), reads),
      "offtarget_share": ratio(classes.get("offtarget", 0), reads),
      "amplicons": amplicons["total"],
      "deletion_share": ratio(amplicons["categories"].get("deletion", 0),
                              amplicons["total"]),
      "internal_5p_share": ratio(internal, primed),
      "internal_sites": s["internal_sites_total"],
      "flucut_written": f["reads"]["written"],
      "flucut_ends_not_located": f["sample"]["ends_not_located"]}


def end_measures(f: dict) -> dict:
  out = {}
  for end, name in ENDS.items():
    table = f["origin"].get(end, {})
    sc = f["scores"].get(end, {})
    get = lambda said, truth: table.get(said, {}).get(truth, 0)
    p = name[0] + "p_"
    out.update({
        p + "called_by_both": sc.get("called", 0),
        p + "same_origin": sc.get("agree", 0),
        p + "internal_called": sc.get("internal_called", 0),
        p + "internal_confirmed": get("internal", "internal"),
        p + "internal_called_mapping_terminal":
            get("internal", "terminal"),
        p + "internal_called_mapping_no_primer":
            get("internal", "no primer"),
        p + "internal_measured": sc.get("internal_measured", 0),
        p + "internal_measured_flucut_terminal":
            get("terminal", "internal"),
        p + "internal_measured_flucut_not_located":
            get("not_located", "internal"),
        p + "internal_measured_flucut_no_primer":
            get("no primer", "internal"),
        p + "terminal_called": sc.get("terminal_called", 0),
        p + "terminal_confirmed": get("terminal", "terminal"),
        p + "terminal_called_mapping_no_primer":
            get("terminal", "no primer"),
        p + "terminal_measured": sc.get("terminal_measured", 0),
        p + "terminal_measured_flucut_not_located":
            get("not_located", "terminal"),
        p + "terminal_measured_flucut_no_primer":
            get("no primer", "terminal")})
    counts = f["position"].get(end, {})
    out[p + "located_by_both"] = sum(counts.values())
    out[p + "within_20_bases"] = sum(counts.get(b, 0) for b in NEAR)
    out[p + "exact_position"] = counts.get("0", 0)
    out[p + "other_reference"] = counts.get("other reference", 0)
  return out


def read_measures(f: dict) -> dict:
  compared = same = 0
  for said, row in f["category"].items():
    for truth, n in row.items():
      if truth in CATEGORY_ORIGIN:
        compared += n
        same += n * (CATEGORY_ORIGIN[said] == CATEGORY_ORIGIN[truth])
  split = {tuple(k.split(",")): n for k, n in f["split"].items()}
  internal = f["trim"].get("internal", {})
  terminal = f["trim"].get("terminal", {})
  written = f["written"]
  return {
      "amplicons_compared": compared, "amplicons_same_origin": same,
      "amplicons_not_compared":
          sum(sum(r.values()) for r in f["category"].values()) - compared,
      "reads_written_mapped":
          sum(n for (_, truth), n in split.items() if truth != "0"),
      "reads_same_amplicon_number":
          sum(n for (said, truth), n in split.items() if said == truth),
      "internal_ends_trimmed": sum(internal.values()),
      "internal_primer_bases_left": internal.get("primer bases left", 0),
      "internal_template_removed": internal.get("template removed", 0),
      "terminal_ends_trimmed": sum(terminal.values()),
      "terminal_terminus_kept": terminal.get("terminus kept", 0),
      "terminal_template_removed": terminal.get("template removed", 0),
      "influenza_reads_not_written":
          written.get("not written", {}).get("influenza", 0)}


def depth_measures(s: dict) -> dict:
  pairs = [(r["length"], s["coverage"][r["name"]].get("agreement"))
           for r in s["references"]]
  pairs = [(n, a) for n, a in pairs if a]
  measured = sum(n * a["measured_mean_depth"] for n, a in pairs)
  return {"depth_ratio": ratio(sum(n * a["predicted_mean_depth"]
                                   for n, a in pairs), measured),
          "depth_difference": ratio(
              sum(n * a["mean_absolute_difference"] for n, a in pairs),
              measured)}


def main(out: str) -> None:
  rows = []
  for row, s in load_summaries():
    entry = {"sample_id": row["sample_id"], "sample": label(row),
             "role": row.get("role", ""), "host": row.get("host", "")}
    entry.update(description(row, s))
    entry.update(provenance(row, s))
    entry.update(end_measures(s["flucut"]))
    entry.update(read_measures(s["flucut"]))
    entry.update(depth_measures(s))
    rows.append(entry)
  pd.DataFrame(rows).to_csv(out, sep="\t", index=False,
                            float_format="%.6g")
  print(f"{len(rows)} samples written to {out}")


if __name__ == "__main__":
  if len(sys.argv) != 2:
    sys.exit(__doc__)
  main(sys.argv[1])
