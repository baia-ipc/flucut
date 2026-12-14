#!/usr/bin/env python3
"""Compare what flucut chooses for the reads of a sample in the order of
the file and in random orders.

Usage:
    compare_orders.py <samples.tsv> <flucut dir> <seeds> <results dir>

samples.tsv: sample and reads_1 (no header). <flucut dir> holds
<sample>/<arm>/flucut_summary.json for the arms order and
seed1 .. seed<seeds>. Writes reference_choice.tsv, subtype_choice.tsv,
scheme_choice.tsv and summary.tsv to <results dir>.
"""

import csv
import json
import os
import statistics
import sys

import edlib


def read_fasta(path: str) -> dict[str, str]:
  seqs, name = {}, None
  with open(path) as f:
    for line in f:
      line = line.strip()
      if line.startswith(">"):
        name = line[1:].split()[0]
        seqs[name] = ""
      elif name:
        seqs[name] += line.upper()
  return seqs


def load(path: str) -> dict | None:
  if not os.path.exists(path):
    return None
  with open(path) as f:
    j = json.load(f)
  sample = j["all"]["sample"]
  choice = (j.get("scheme") or {}).get("choice") or {}
  return {
      "segments": {s["segment"]: s for s in sample.get("segments", [])},
      "subtype": sample.get("subtype") or "NA",
      "scheme": choice.get("influenza_a_scheme") or
                (j.get("scheme") or {}).get("name") or "NA",
      "references": (j.get("references") or {}).get("file"),
  }


def distance(a: str, b: str, seqs: dict[str, str]) -> float | None:
  """Edits between two references over the longer one."""
  if a == b:
    return 0.0
  if a not in seqs or b not in seqs:
    return None
  edits = edlib.align(seqs[a], seqs[b], mode="NW")["editDistance"]
  return round(edits / max(len(seqs[a]), len(seqs[b])), 4)


def chosen(run: dict | None, segment: int) -> str:
  seg = (run or {}).get("segments", {}).get(segment) or {}
  return seg.get("reference") or "NA"


def reference_rows(sample: str, runs: dict, arms: list[str],
                   seqs: dict) -> list[dict]:
  order = runs["order"]
  rows = []
  for segment, seg in sorted(order["segments"].items()):
    base = chosen(order, segment)
    if base == "NA":
      continue
    others = {a: chosen(runs[a], segment) for a in arms if runs.get(a)}
    differing = {a: r for a, r in others.items() if r != base}
    dist = [distance(base, r, seqs) for r in differing.values()]
    known = [d for d in dist if d is not None]
    rows.append({
        "sample": sample, "segment": segment, "gene": seg.get("gene", ""),
        "reference_order": base, "seeds": len(others),
        "seeds_same": len(others) - len(differing),
        "seeds_different": len(differing),
        "other_references": ",".join(sorted(set(differing.values()))),
        "max_difference": max(known) if known else 0.0})
  return rows


def label_rows(sample: str, runs: dict, arms: list[str], key: str) -> dict:
  base = runs["order"][key]
  others = {a: runs[a][key] for a in arms if runs.get(a)}
  differing = {a: v for a, v in others.items() if v != base}
  return {"sample": sample, f"{key}_order": base, "seeds": len(others),
          "seeds_different": len(differing),
          f"other_{key}s": ",".join(sorted(set(differing.values())))}


def write(path: str, rows: list[dict]) -> None:
  if not rows:
    return
  with open(path, "w", newline="") as f:
    w = csv.DictWriter(f, list(rows[0]), delimiter="\t")
    w.writeheader()
    w.writerows(rows)


def summarize(refs, subs, schemes, samples, seeds) -> list[dict]:
  differing = [r for r in refs if r["seeds_different"]]
  runs = sum(r["seeds"] for r in refs)
  runs_diff = sum(r["seeds_different"] for r in refs)
  dists = [r["max_difference"] for r in differing]

  def row(what, value, counts):
    return {"what": what, "value": value, "counts": counts}

  return [
      row("samples", samples, "samples compared"),
      row("seeds", seeds, "random orders per sample"),
      row("segments", len(refs), "sample-segment pairs with a chosen "
          "reference in the order of the file"),
      row("segments_with_a_different_reference", len(differing),
          "pairs where at least one random order chose another reference"),
      row("runs_with_a_different_reference", f"{runs_diff} of {runs}",
          "pair x random order"),
      row("largest_difference_between_references",
          max(dists) if dists else 0.0,
          "edits over length, between the reference of the file order and "
          "the most different other one"),
      row("median_difference_when_different",
          statistics.median(dists) if dists else 0.0,
          "the same, over the pairs with a different reference"),
      row("samples_with_another_subtype",
          sum(bool(s["seeds_different"]) for s in subs),
          "samples where a random order named another subtype"),
      row("samples_with_another_scheme",
          sum(bool(s["seeds_different"]) for s in schemes),
          "samples where a random order chose another primer scheme"),
  ]


def main() -> None:
  if len(sys.argv) != 5:
    sys.exit(__doc__)
  samples_file, flucut, seeds, out = sys.argv[1:]
  seeds = int(seeds)
  arms = [f"seed{k}" for k in range(1, seeds + 1)]
  with open(samples_file) as f:
    samples = [line.split("\t")[0].rstrip("\n") for line in f if line.strip()]
  refs, subs, schemes = [], [], []
  cache: dict[str, dict] = {}
  for sample in samples:
    runs = {a: load(os.path.join(flucut, sample, a, "flucut_summary.json"))
            for a in ["order"] + arms}
    if not runs["order"]:
      continue
    path = runs["order"]["references"]
    if path and path not in cache:
      cache[path] = read_fasta(path) if os.path.exists(path) else {}
    refs += reference_rows(sample, runs, arms, cache.get(path, {}))
    subs.append(label_rows(sample, runs, arms, "subtype"))
    schemes.append(label_rows(sample, runs, arms, "scheme"))
  os.makedirs(out, exist_ok=True)
  for name, rows in (("reference_choice", refs), ("subtype_choice", subs),
                     ("scheme_choice", schemes)):
    write(os.path.join(out, name + ".tsv"), rows)
  write(os.path.join(out, "summary.tsv"),
        summarize(refs, subs, schemes, len(subs), seeds))


if __name__ == "__main__":
  main()
