"""What flucut reports about the markers and the subtype of a sample.

From the JSON summary (flucut_summary.json, the section of the whole
input): the subtype named, the second subtype remarked on the HA and the
NA, the value of each marker with its verdict, and the cleavage site.
A value flucut does not give is None.
"""

import json

GENES = ["HA", "NA"]
CLEAVAGE = "cleavage-site"
CALLED_VERDICTS = {"firm", "confirm"}


def section(summary):
  """The section of the whole input: `all`, or the first group."""
  return summary.get("all") or summary["groups"][0]


def split_subtype(name):
  """(HA, NA) subtype of a name such as H3N2; an influenza B sample
  (named B) gives B for both."""
  if not name or name == "none":
    return None, None
  if name.startswith("B"):
    return "B", "B"
  h, _, n = name.partition("N")
  return h or None, ("N" + n) if n else None


def second_subtype(sample, gene):
  """(remarked, name) of the second subtype of a gene: flucut remarks
  one when the reads of another subtype are in excess of the threshold."""
  entry = (sample.get("subtype_reads") or {}).get(gene.lower())
  if not entry:
    return False, ""
  return bool(entry.get("above_threshold")), entry.get("second") or ""


def marker_calls(whole):
  """{marker: {value, reads, verdict, values}}; `values` maps each value
  read to its share of the reads."""
  calls = {}
  for m in whole.get("markers", []):
    calls[m["name"]] = {
        "value": m.get("value"), "reads": m.get("reads", 0),
        "verdict": m.get("verdict", ""),
        "values": {v["value"]: v["share"] for v in m.get("values", [])}}
  cleavage = whole.get("cleavage_site") or {}
  verdict = cleavage.get("verdict", "")
  calls[CLEAVAGE] = {
      "value": cleavage.get("protein") if verdict in CALLED_VERDICTS
      else None,
      "reads": cleavage.get("reads", 0), "verdict": verdict,
      "values": {s["protein"]: s["share"]
                 for s in cleavage.get("sites", [])}}
  return calls


def read_summary(path):
  """{subtype, ha, na, second_ha, second_na, markers} from a summary."""
  whole = section(json.load(open(path)))
  sample = whole["sample"]
  ha, na = split_subtype(sample.get("subtype"))
  remarks = {g: second_subtype(sample, g) for g in GENES}
  return {"subtype": sample.get("subtype") or "none", "ha": ha, "na": na,
          "second_ha": remarks["HA"], "second_na": remarks["NA"],
          "reads": whole["reads"]["in"], "markers": marker_calls(whole)}
