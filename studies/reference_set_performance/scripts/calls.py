"""What a flucut summary says about the subtype, the references chosen
for each segment and the markers of a sample: the summary read as
marker_calls_vs_genome reads it, with the chosen references added."""

import json
import os
import re
import sys

REPO = os.path.join(os.path.dirname(os.path.abspath(__file__)),
                    "..", "..", "..")
sys.path.insert(0, os.path.join(REPO, "studies", "marker_calls_vs_genome",
                                "scripts"))
from flucut_calls import marker_calls, section, split_subtype  # noqa: E402

STRAIN_SUBTYPE = re.compile(r"\((H\d+)(N\d+)\)")
PANEL_SUBTYPE = re.compile(r"_([HN]\d+)$")


def reference_subtypes(fasta, data_root):
  """{record name: (ha, na)} from the headers of a reference FASTA: the
  subtype in the strain name ('(H5N1)'), or the name of an IRMA record
  (A_HA_H5: the HA only)."""
  path = fasta if os.path.isabs(fasta) else os.path.join(data_root, fasta)
  found = {}
  with open(path) as handle:
    for line in handle:
      if not line.startswith(">"):
        continue
      name = line[1:].split()[0]
      strain = STRAIN_SUBTYPE.search(line)
      panel = PANEL_SUBTYPE.search(name)
      if strain:
        found[name] = (strain.group(1), strain.group(2))
      elif panel and panel.group(1).startswith("H"):
        found[name] = (panel.group(1), "")
      elif panel:
        found[name] = ("", panel.group(1))
      else:
        found[name] = ("", "")
  return found


def read(path, data_root):
  """The summary of a run: {subtype, ha, na, markers, segments}; each
  segment has gene, number, reference, reference_segment and the HA and NA
  subtype of the reference ('' where unknown)."""
  with open(path) as handle:
    summary = json.load(handle)
  whole = section(summary)
  sample = whole["sample"]
  ha, na = split_subtype(sample.get("subtype"))
  info = {r["name"]: r for r in summary["references"]["sequences"]}
  subtypes = reference_subtypes(summary["references"]["file"], data_root)
  segments = []
  for s in sample.get("segments") or []:
    ref = s.get("reference") or ""
    segments.append({
        "gene": s["gene"], "number": s["segment"], "reference": ref,
        "reference_segment": info.get(ref, {}).get("segment", ""),
        "reference_ha": subtypes.get(ref, ("", ""))[0],
        "reference_na": subtypes.get(ref, ("", ""))[1]})
  return {"subtype": sample.get("subtype") or "none", "ha": ha, "na": na,
          "markers": marker_calls(whole), "segments": segments,
          "references": summary["references"]["file"]}
