"""What one flucut run reports, as a flat row, from its flucut_summary.json
and its log.

As a program, the virus a run found (A, B, or - if none):

  python3 summary_fields.py virus <flucut_summary.json>
"""

import json
import re
import sys

NA = "NA"
ENDS = ["left_terminal", "left_internal", "left_unknown",
        "right_terminal", "right_internal", "right_unknown"]
COLUMNS = ["virus", "subtype", "ha_subtype", "na_subtype", "state",
           "flags", "segments_expected", "segments_found",
           "segments_complete", "reads_in", "reads_written", "bases_in",
           "bases_written", "both_primers", "one_primer", "no_primer",
           *ENDS, "ends_unknown", "internal_sites", "internal_site_list",
           "warnings", "messages", "reference_sequences"]


def load(path):
  with open(path) as f:
    return json.load(f)


def get(d, *keys):
  """d[k1][k2]... or NA where a level is missing or None"""
  for k in keys:
    if not isinstance(d, dict) or d.get(k) is None:
      return NA
    d = d[k]
  return d


def virus(summary):
  v = get(summary, "all", "sample", "virus")
  return "-" if v == NA else v


def subtype_of(sample, gene):
  return get(sample, "subtype_reads", gene, "leading")


def ends_fields(summary):
  ends = get(summary, "all", "ends")
  out = {}
  for e in ENDS:
    side, kind = e.split("_")
    out[e] = get(ends, side, kind)
  unknown = [out["left_unknown"], out["right_unknown"]]
  out["ends_unknown"] = NA if NA in unknown else sum(unknown)
  return out


def site_list(summary):
  sites = get(summary, "all", "internal_sites")
  if sites == NA:
    return 0, ""
  text = ["%s:%s:%s:%s" % (s["end"], s["reference"], s["position"],
                           s["reads"]) for s in sites]
  return len(sites), ";".join(text)


def message_lines(log_text):
  """the warnings and errors of a flucut log, without time and output path"""
  found = []
  for line in log_text.splitlines():
    m = re.match(r"# \S+ \S+ \| (WARNING|ERROR) \| (.*)", line)
    if m:
      found.append(m.group(1) + ": " + re.sub(r"^\S+\.fastq\.gz: ", "",
                                              m.group(2)))
  return found


def markers(summary):
  """marker name -> value called ("-" where no value is supported)"""
  found = get(summary, "all", "markers")
  if found == NA:
    return {}
  return {m["name"]: (m.get("value") or "-") for m in found}


def flags(sample):
  found = sample.get("flags") if isinstance(sample, dict) else None
  return ",".join(sorted(found or []))


def row(summary, log_text=""):
  """the columns of one run (COLUMNS) as a dict"""
  s = get(summary, "all", "sample")
  r = get(summary, "all", "reads")
  messages = message_lines(log_text)
  n_sites, sites = site_list(summary)
  refs = get(summary, "references", "sequences")
  out = {
    "virus": get(s, "virus"), "subtype": get(s, "subtype"),
    "ha_subtype": subtype_of(s, "ha"), "na_subtype": subtype_of(s, "na"),
    "state": get(s, "state"),
    "flags": flags(s),
    "segments_expected": get(s, "segments_expected"),
    "segments_found": get(s, "segments_found"),
    "segments_complete": get(s, "segments_complete"),
    "reads_in": get(r, "in"), "reads_written": get(r, "written"),
    "bases_in": get(r, "bases_in"),
    "bases_written": get(r, "bases_written"),
    "both_primers": get(r, "both_primers"),
    "one_primer": get(r, "one_primer"), "no_primer": get(r, "no_primer"),
    "internal_sites": n_sites, "internal_site_list": sites,
    "warnings": len(messages), "messages": " | ".join(messages),
    "reference_sequences": 0 if refs == NA else len(refs),
  }
  out.update(ends_fields(summary))
  return out


if __name__ == "__main__":
  if len(sys.argv) == 3 and sys.argv[1] == "virus":
    print(virus(load(sys.argv[2])))
  else:
    sys.exit(__doc__)
