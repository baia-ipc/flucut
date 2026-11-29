"""What flucut reports on each sample, from its JSON summaries, as three
tables: one row per read file (input group), one per read file and
segment, and one per internal priming site flucut lists. `internal_share` of a
segment is the share of its depth from reads internally primed at either
end. Outputs written before the rename of the categories are read as
well (STORED_NAMES).

Command line:

  python -m studylib.flucut_tables <out dir> <sample>=<flucut_summary.json>...

writes flucut_runs.tsv, flucut_segments.tsv and flucut_internal_sites.tsv
into <out dir>, rows by sample (in the order given), read file, then as
flucut writes them. The first column, `run`, names the sample.
"""

import csv
import json
import os
import sys

from predictions_eval.flucut_names import (
  CT_VALUES, SEGMENT_INTERNAL_SHARES, present_name)

RUNS = ["run", "file", "reads_in", "bases_in", "bases_out",
        "bases_removed_share", "max_errors", "max_errors_mode", "virus",
        "subtype", "state", "segments_complete", "flags",
        "left_terminal", "left_internal", "left_unknown",
        "right_terminal", "right_internal", "right_unknown",
        "left_primer_share", *CT_VALUES, "internal_sites", "cleavage_site",
        "cleavage_support", "cleavage_verdict", "markers"]
SEGMENTS = ["run", "file", "segment", "gene", "reference", "state",
            "mean_depth", "covered", "internal_share", "deletion_share"]
SITES = ["run", "file", "gene", "reference", "end", "position", "from",
         "to", "reads"]


def share(n, total):
  return "%.4f" % (n / total) if total else "NA"


def rows(sample, summary):
  """the rows of the three tables for one sample"""
  runs, segments, sites = [], [], []
  me = summary["settings"]["max_errors"]
  for g in sorted(summary["groups"], key=lambda g: g["name"]):
    s, r, e = g["sample"], g["reads"], g["ends"]
    c = {present_name(k): v for k, v in g["written_by_category"].items()}
    gene = {x["reference"]: x["gene"] for x in s["segments"]}
    left = sum(e["left"].values())
    cs = g.get("cleavage_site") or {}
    runs.append([
      sample, g["name"], r["in"], r["bases_in"], r["bases_written"],
      share(r["bases_in"] - r["bases_written"], r["bases_in"]),
      me["value"], me["mode"], s["virus"], s["subtype"], s["state"],
      s["segments_complete"], ",".join(sorted(s["flags"])),
      e["left"]["terminal"], e["left"]["internal"], e["left"]["unknown"],
      e["right"]["terminal"], e["right"]["internal"],
      e["right"]["unknown"], share(left, r["in"]),
      *[c.get(k, 0) for k in CT_VALUES], len(g["internal_sites"]),
      cs.get("protein", "NA"), cs.get("support", "NA"),
      cs.get("verdict", "NA"), len(g["markers"])])
    for x in s["segments"]:
      x = {present_name(k): v for k, v in x.items()}
      primed = sum(x.get(k, 0) for k in SEGMENT_INTERNAL_SHARES)
      segments.append([sample, g["name"], x["segment"], x["gene"],
                       x["reference"], x["state"], x["mean_depth"],
                       x["covered"], primed, x["deletion"]])
    for x in g["internal_sites"]:
      sites.append([sample, g["name"], gene.get(x["reference"], "NA"),
                    x["reference"], x["end"], x["position"], x["from"],
                    x["to"], x["reads"]])
  return runs, segments, sites


def write(path, header, table):
  with open(path, "w") as f:
    w = csv.writer(f, delimiter="\t", lineterminator="\n")
    w.writerow(header)
    w.writerows(table)


def tables(samples, out_dir):
  """<samples>: (name, path of flucut_summary.json) pairs"""
  out = ([], [], [])
  for name, path in samples:
    with open(path) as f:
      for table, new in zip(out, rows(name, json.load(f))):
        table.extend(new)
  for (file, header), table in zip(
      (("flucut_runs.tsv", RUNS), ("flucut_segments.tsv", SEGMENTS),
       ("flucut_internal_sites.tsv", SITES)), out):
    write(os.path.join(out_dir, file), header, table)


def main(argv=None):
  argv = sys.argv[1:] if argv is None else argv
  if len(argv) < 2:
    print(__doc__, file=sys.stderr)
    return 1
  tables([a.split("=", 1) for a in argv[1:]], argv[0])
  return 0


if __name__ == "__main__":
  sys.exit(main())
