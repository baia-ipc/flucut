#!/usr/bin/env python3
"""Compare what flucut chooses and reports for the reads of a sample in
the order of the file, in random orders, and from the first reads only.

Usage:
    compare_orders.py <samples.tsv> <flucut dir> <seeds> <results dir>

samples.tsv: sample and reads_1 (no header). <flucut dir> holds
<sample>/<arm>/flucut_summary.json for the arms order, first and
seed1 .. seed<seeds>. Writes reference_choice.tsv, subtype_choice.tsv,
scheme_choice.tsv, segment_values.tsv, first_reads_mix.tsv and
summary.tsv to <results dir>.
"""

import csv
import json
import os
import statistics
import sys

import edlib

VALUES = ("deletion", "internal_5p", "internal_3p")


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
    first = chosen(runs.get("first"), segment)
    rows.append({
        "sample": sample, "segment": segment, "gene": seg.get("gene", ""),
        "reference_order": base, "seeds": len(others),
        "seeds_same": len(others) - len(differing),
        "seeds_different": len(differing),
        "other_references": ",".join(sorted(set(differing.values()))),
        "max_difference": max(known) if known else 0.0,
        "reference_first": first,
        "first_same": "yes" if first == base else "no"})
  return rows


def label_rows(sample: str, runs: dict, arms: list[str], key: str) -> dict:
  base = runs["order"][key]
  others = {a: runs[a][key] for a in arms if runs.get(a)}
  differing = {a: v for a, v in others.items() if v != base}
  first = (runs.get("first") or {}).get(key, "NA")
  return {"sample": sample, f"{key}_order": base, "seeds": len(others),
          "seeds_different": len(differing),
          f"other_{key}s": ",".join(sorted(set(differing.values()))),
          f"{key}_first": first}


def value_rows(sample: str, runs: dict, arms: list[str]) -> list[dict]:
  rows = []
  for segment, seg in sorted(runs["order"]["segments"].items()):
    for name in VALUES:
      base = seg.get(name)
      vals = [(runs[a]["segments"].get(segment) or {}).get(name)
              for a in arms if runs.get(a)]
      vals = [v for v in vals if v is not None]
      if base is None or not vals:
        continue
      rows.append({"sample": sample, "segment": segment,
                   "gene": seg.get("gene", ""), "measure": name,
                   "order": base, "seed_min": min(vals), "seed_max": max(vals),
                   "max_abs_difference": round(
                       max(abs(v - base) for v in vals), 4)})
  return rows


def base_shares(run: dict | None) -> dict[int, float]:
  """The share of the bases placed on each segment."""
  if not run:
    return {}
  bases = {n: s.get("mean_depth", 0) * s.get("length", 0)
           for n, s in run["segments"].items()}
  total = sum(bases.values()) or 1
  return {n: b / total for n, b in bases.items()}


def mix_rows(sample: str, runs: dict) -> list[dict]:
  whole, first = base_shares(runs["order"]), base_shares(runs.get("first"))
  return [{"sample": sample, "segment": n,
           "gene": runs["order"]["segments"][n].get("gene", ""),
           "share_all_reads": round(whole[n], 4),
           "share_first_reads": round(first.get(n, 0.0), 4),
           "difference": round(first.get(n, 0.0) - whole[n], 4)}
          for n in sorted(whole)]


def write(path: str, rows: list[dict]) -> None:
  if not rows:
    return
  with open(path, "w", newline="") as f:
    w = csv.DictWriter(f, list(rows[0]), delimiter="\t")
    w.writeheader()
    w.writerows(rows)


def summarize(refs, subs, schemes, values, mix, samples, seeds) -> list[dict]:
  differing = [r for r in refs if r["seeds_different"]]
  runs = sum(r["seeds"] for r in refs)
  runs_diff = sum(r["seeds_different"] for r in refs)
  dists = [r["max_difference"] for r in differing]
  big = [v for v in values if v["max_abs_difference"] > 0.05]
  diffs = [abs(m["difference"]) for m in mix]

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
      row("segments_first_reads_other_reference",
          sum(r["first_same"] == "no" for r in refs),
          "pairs where the first reads alone chose another reference"),
      row("samples_with_another_subtype",
          sum(bool(s["seeds_different"]) for s in subs),
          "samples where a random order named another subtype"),
      row("samples_with_another_scheme",
          sum(bool(s["seeds_different"]) for s in schemes),
          "samples where a random order chose another primer scheme"),
      row("values_changed_over_5_points", f"{len(big)} of {len(values)}",
          "segment x measure (deletion, internal 5' and 3' share) whose "
          "share differs by more than 0.05 in a random order"),
      row("median_share_difference_first_reads",
          statistics.median(diffs) if diffs else 0.0,
          "absolute difference of the share of bases of a segment, first "
          "reads against all reads"),
  ]


def main() -> None:
  if len(sys.argv) != 5:
    sys.exit(__doc__)
  samples_file, flucut, seeds, out = sys.argv[1:]
  seeds = int(seeds)
  arms = [f"seed{k}" for k in range(1, seeds + 1)]
  with open(samples_file) as f:
    samples = [line.split("\t")[0].rstrip("\n") for line in f if line.strip()]
  refs, subs, schemes, values, mix = [], [], [], [], []
  cache: dict[str, dict] = {}
  for sample in samples:
    runs = {a: load(os.path.join(flucut, sample, a, "flucut_summary.json"))
            for a in ["order", "first"] + arms}
    if not runs["order"]:
      continue
    path = runs["order"]["references"]
    if path and path not in cache:
      cache[path] = read_fasta(path) if os.path.exists(path) else {}
    refs += reference_rows(sample, runs, arms, cache.get(path, {}))
    subs.append(label_rows(sample, runs, arms, "subtype"))
    schemes.append(label_rows(sample, runs, arms, "scheme"))
    values += value_rows(sample, runs, arms)
    mix += mix_rows(sample, runs)
  os.makedirs(out, exist_ok=True)
  for name, rows in (("reference_choice", refs), ("subtype_choice", subs),
                     ("scheme_choice", schemes), ("segment_values", values),
                     ("first_reads_mix", mix)):
    write(os.path.join(out, name + ".tsv"), rows)
  write(os.path.join(out, "summary.tsv"),
        summarize(refs, subs, schemes, values, mix, len(subs), seeds))


if __name__ == "__main__":
  main()
