#!/usr/bin/env python3
"""
One row per sample and segment: the coverage by read origin that flucut
draws against the depth measured by mapping, the state of the segment
according to each, and the complete amplicons (number, most frequent
length, short ones) according to each.

Usage:
    segment_table.py <out.tsv>
"""

import sys

import numpy as np
import pandas as pd

from summaries import (FLUCUT_ORIGIN, MEASURED_ORIGIN, ORIGINS,
                       load_summaries, ratio)

LOW_FRACTION = 0.5     # below this share of positions deep enough: low


def bands(profiles: dict, classes: dict) -> dict[str, np.ndarray]:
  """Depth along the reference of each of the four read origins."""
  length = len(next(iter(profiles.values())))
  out = {origin: np.zeros(length) for origin in ORIGINS}
  for category, depth in profiles.items():
    out[classes[category]] += np.asarray(depth, dtype=float)
  return out


def state(total: np.ndarray, min_depth: int, complete: float) -> str:
  """The state of a segment from its depth, by the rule of flucut:
  complete when at least the share `complete` of its positions has
  `min_depth` reads."""
  if total.sum() == 0:
    return "missing"
  well = float((total >= min_depth).mean())
  return "complete" if well >= complete else \
      "low" if well < LOW_FRACTION else "partial"


def internal(bands_of: dict):
  """The depth of the reads primed internally, at either end."""
  return bands_of["internal_5p"] + bands_of["internal_3p"]


def coverage_measures(cover: dict, min_depth: int, complete: float) -> dict:
  measured = bands(cover["measured"], MEASURED_ORIGIN)
  m_total = sum(measured.values())
  out = {"measured_mean_depth": float(m_total.mean()),
         "measured_median_depth": float(np.median(m_total)),
         "measured_state": state(m_total, min_depth, complete),
         "measured_well_covered": float((m_total >= min_depth).mean()),
         "measured_deletion_share":
             ratio(measured["deletion"].sum(), m_total.sum()),
         "measured_internal_share":
             ratio(internal(measured).sum(), m_total.sum()),
         "measured_internal_5p_share":
             ratio(measured["internal_5p"].sum(), m_total.sum()),
         "measured_internal_3p_share":
             ratio(measured["internal_3p"].sum(), m_total.sum())}
  if not cover.get("predicted"):
    return out
  predicted = bands(cover["predicted"], FLUCUT_ORIGIN)
  p_total = sum(predicted.values())
  total_difference = np.abs(p_total - m_total).sum()
  band_difference = sum(np.abs(predicted[o] - measured[o]).sum()
                        for o in ORIGINS)
  agreement = cover["agreement"]
  out.update({
      "flucut_mean_depth": float(p_total.mean()),
      "depth_ratio": ratio(p_total.sum(), m_total.sum()),
      "depth_difference": ratio(total_difference, m_total.sum()),
      "correlation": agreement["correlation"],
      # depth drawn under another origin than the measured one, beyond
      # what the difference of the totals explains
      "depth_in_other_band":
          ratio((band_difference - total_difference) / 2, m_total.sum()),
      "deletion_depth_ratio": ratio(predicted["deletion"].sum(),
                                    measured["deletion"].sum()),
      "internal_depth_ratio": ratio(internal(predicted).sum(),
                                    internal(measured).sum()),
      "internal_5p_depth_ratio": ratio(predicted["internal_5p"].sum(),
                                       measured["internal_5p"].sum()),
      "internal_3p_depth_ratio": ratio(predicted["internal_3p"].sum(),
                                       measured["internal_3p"].sum())})
  return out


def amplicon_measures(entry: dict) -> dict:
  out = {"complete_amplicons_mapping": entry["amplicons"],
         "main_length_mapping": entry["main_length"],
         "short_mapping": entry["short"]}
  said = entry.get("flucut")
  if said:
    out.update({"complete_amplicons_flucut": said["amplicons"],
                "main_length_flucut": said["main_length"],
                "short_flucut": said["short"]})
  return out


def sample_segments(sid: str, s: dict) -> list[dict]:
  summary = s["flucut"]["summary"]
  min_depth, complete = summary["min_depth"], summary["complete_fraction"]
  said = {seg["gene"]: seg for seg in summary["sample"]["segments"]}
  amplicons = {c["reference"]: c for c in s["complete_amplicons"]}
  pairs = {seg["gene"]: seg for seg in s["subtype"]["segments"]}
  rows, seen = [], set()
  for ref in s["references"]:
    gene = ref["gene"]
    seen.add(gene)
    row = {"sample_id": sid, "gene": gene, "reference": ref["name"],
           "flucut_reference":
               pairs.get(gene, {}).get("flucut_reference"),
           "read_identity": ref["identity"],
           "amplicons": ref["amplicons"]}
    row.update(coverage_measures(s["coverage"][ref["name"]], min_depth,
                                 complete))
    if gene in said:
      row.update(flucut_state=said[gene]["state"],
                 flucut_well_covered=said[gene]["well_covered"],
                 flucut_median_depth=said[gene]["median_depth"],
                 flucut_deletion_share=said[gene]["deletion"])
    if ref["name"] in amplicons:
      row.update(amplicon_measures(amplicons[ref["name"]]))
    rows.append(row)
  for gene, seg in said.items():     # segments the mapping did not find
    if gene not in seen:
      rows.append({"sample_id": sid, "gene": gene,
                   "flucut_reference": seg["reference"],
                   "measured_state": "missing",
                   "flucut_state": seg["state"],
                   "flucut_median_depth": seg["median_depth"]})
  return rows


def main(out: str) -> None:
  rows = []
  for row, s in load_summaries():
    rows += sample_segments(row["sample_id"], s)
  pd.DataFrame(rows).to_csv(out, sep="\t", index=False,
                            float_format="%.5g")
  print(f"{len(rows)} segments written to {out}")


if __name__ == "__main__":
  if len(sys.argv) != 2:
    sys.exit(__doc__)
  main(sys.argv[1])
