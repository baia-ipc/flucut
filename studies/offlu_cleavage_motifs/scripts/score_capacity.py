#!/usr/bin/env python3
"""What flucut read at the site of every simulated genome, against what
the genome carries.

Usage:
    score_capacity.py <capacity dir>

Reads genomes/truth.tsv and sites/<error>/<id>.json and writes
results/capacity.tsv (one row per genome and error rate) and
results/capacity_by_length.tsv (the rows counted by the length of the
motif).
"""

import collections
import json
import os
import sys

import panel_listing as listing
from studylib.tables import read_tsv, write_tsv

WIDE_AA = 20
SITE_AA = 8


def row_of(truth: dict, error: str, path: str, motifs: list[dict]) -> dict:
  with open(path) as f:
    kept = json.load(f)
  site = kept.get("cleavage_site") or {}
  listed = site.get("listed_motif") or {}
  status, expected = listing.find(motifs, truth["wide"])
  as_ = listed.get("listed_as") or {}
  return {
      "id": truth["id"], "kind": truth["kind"], "motif": truth["motif"],
      "length": truth["length"], "error": error,
      "reads_at_site": site.get("reads", 0),
      "reads_over_wide": listed.get("reads", 0),
      "site_read": site.get("protein") or "",
      "site_ok": (site.get("protein") or "") != "" and
                 truth["wide"].endswith(site.get("protein") or "?"),
      "wide_read": listed.get("residues") or "",
      "wide_ok": (listed.get("residues") or "") == truth["wide"],
      "wide_support": listed.get("support", ""),
      "basic_run": listed.get("basic_run", ""),
      "basic_run_ok": listed.get("basic_run") == int(truth["basic_run"]),
      "expected_status": status,
      "status": listed.get("status", "no_site"),
      "status_ok": listed.get("status") == status,
      "listed_motif": as_.get("motif", ""),
      "expected_motif": expected["motif"] if expected else "",
      "verdict": site.get("verdict", ""),
  }


def main() -> None:
  out = sys.argv[1]
  here = os.path.dirname(os.path.abspath(__file__))
  repo = os.path.normpath(os.path.join(here, "..", "..", ".."))
  motifs = listing.read_motifs(os.path.join(repo, "metadata",
                                            "cleavage_motifs.yaml"))
  truth = {t["id"]: t for t in read_tsv(os.path.join(out, "genomes",
                                                     "truth.tsv"))}
  rows = []
  sites = os.path.join(out, "sites")
  for error in sorted(os.listdir(sites)):
    for ident in sorted(truth):
      path = os.path.join(sites, error, ident + ".json")
      if os.path.exists(path):
        rows.append(row_of(truth[ident], error, path, motifs))
  write_tsv(os.path.join(out, "results", "capacity.tsv"), rows)
  count = collections.defaultdict(lambda: collections.Counter())
  for r in rows:
    key = (r["error"], r["kind"], int(r["length"]))
    c = count[key]
    c["genomes"] += 1
    c["site_ok"] += r["site_ok"]
    c["wide_ok"] += r["wide_ok"]
    c["status_ok"] += r["status_ok"]
    c["basic_run_ok"] += r["basic_run_ok"]
  summary = [{"error": e, "kind": k, "motif_length": n, **count[(e, k, n)]}
             for e, k, n in sorted(count)]
  write_tsv(os.path.join(out, "results", "capacity_by_length.tsv"), summary)
  print(f"{len(rows)} genomes read")


if __name__ == "__main__":
  main()
