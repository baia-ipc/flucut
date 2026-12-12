#!/usr/bin/env python3
"""What the list of OFFLU says of the motif each sample carries.

listing.tsv          one row per sample: the subtype and the verdict of
                     flucut, the 8 residues of the site, the residues
                     over the wider window with the reads carrying them,
                     and the listed motif they end with
listing_summary.tsv  the samples counted by subtype and by what the list
                     says of their motif

Usage:
    listing_table.py <results dir>
"""

import collections
import json
import os
import sys

from studylib.tables import write_tsv

FIELDS = ["sample", "subtype", "verdict", "site", "site_support",
          "wide_residues", "wide_reads", "wide_support", "status",
          "listed_motif", "listed_subtype", "listed_table",
          "listed_rows", "listed_source"]


def subtype_class(subtype: str) -> str:
  """H5, H7 or other, from the subtype flucut named (e.g. H5N1)."""
  if subtype.startswith("H5"):
    return "H5"
  if subtype.startswith("H7"):
    return "H7"
  return "other" if subtype else "none"


def row_of(sample: str, path: str) -> dict:
  with open(path) as f:
    kept = json.load(f)
  site = kept.get("cleavage_site") or {}
  listed = site.get("listed_motif") or {}
  as_ = listed.get("listed_as") or {}
  entries = as_.get("entries") or []
  tables = sorted({e["table"] for e in entries})
  return {
      "sample": sample,
      "subtype": kept.get("subtype") or "",
      "verdict": site.get("verdict", ""),
      "site": site.get("protein") or "",
      "site_support": site.get("support", ""),
      "wide_residues": listed.get("residues") or "",
      "wide_reads": listed.get("reads", ""),
      "wide_support": listed.get("support", ""),
      "status": listed.get("status", "no_site"),
      "listed_motif": as_.get("motif", ""),
      "listed_subtype": as_.get("subtype", ""),
      "listed_table": ",".join(str(t) for t in tables),
      "listed_rows": as_.get("rows", ""),
      "listed_source": "; ".join(e["source"] for e in entries),
  }


def summary_of(rows: list[dict]) -> list[dict]:
  count = collections.Counter(
      (subtype_class(r["subtype"]), r["status"]) for r in rows)
  statuses = sorted({s for _, s in count})
  out = []
  for cls in ("H5", "H7", "other", "none"):
    total = sum(n for (c, _), n in count.items() if c == cls)
    if total:
      out.append({"hemagglutinin": cls, "samples": total,
                  **{s: count[(cls, s)] for s in statuses}})
  return out


def main() -> None:
  results = sys.argv[1]
  sites = os.path.join(results, "sites")
  rows = []
  # a sample name may hold a slash (run/barcode): its directory is nested
  for here, _, files in sorted(os.walk(sites)):
    if "cleavage_site.json" in files:
      rows.append(row_of(os.path.relpath(here, sites),
                         os.path.join(here, "cleavage_site.json")))
  write_tsv(os.path.join(results, "listing.tsv"), rows, FIELDS)
  summary = summary_of(rows)
  write_tsv(os.path.join(results, "listing_summary.tsv"), summary,
            list(summary[0]) if summary else ["samples"])
  print(f"{len(rows)} samples")


if __name__ == "__main__":
  main()
