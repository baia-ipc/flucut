#!/usr/bin/env python3
"""
The agreement measures of each sample as shares, from the count tables:
one row per sample, with numerator and denominator of every share, so
that pooled values and per-sample distributions come from one table.

Usage:
    sample_measures.py <results_dir>

Reads samples.tsv, read_class_counts.tsv, segments.tsv and
site_agreement.tsv; writes sample_measures.tsv and measures.tsv (the
list of measures: name, meaning, numerator, denominator and the table
holding the values; the precision, recall and F1 of the end calls are listed
with them, their values being written by precision_recall.py).
"""

import sys

import pandas as pd

from end_call_tables import end_call_measures
from studylib.tables import read_frame
from summaries import ORIGINS

# name: (numerator column(s), denominator column(s), meaning)
END_MEASURES = {
    "same_origin": (["5p_same_origin", "3p_same_origin"],
                    ["5p_called_by_both", "3p_called_by_both"],
                    "ends called terminal or internal by both methods "
                    "that get the same call"),
    "same_origin_5p": (["5p_same_origin"], ["5p_called_by_both"],
                       "the same, 5' ends only"),
    "same_origin_3p": (["3p_same_origin"], ["3p_called_by_both"],
                       "the same, 3' ends only"),
    "internal_5p_confirmed": (
        ["5p_internal_confirmed"],
        ["5p_internal_confirmed", "5p_internal_called_mapping_terminal"],
        "5' ends flucut calls internal, with a primer found by the "
        "mapping, that the mapping places inside the segment"),
    "internal_5p_confirmed_or_primer_seen": (
        ["5p_internal_confirmed"], ["5p_internal_called"],
        "5' ends flucut calls internal that the mapping places inside "
        "the segment with a primer (ends without a primer in the mapping "
        "count against flucut)"),
    "internal_5p_found": (["5p_internal_confirmed"], ["5p_internal_measured"],
                          "5' ends the mapping calls internal that flucut "
                          "calls internal"),
    "internal_5p_called_terminal": (
        ["5p_internal_measured_flucut_terminal"], ["5p_internal_measured"],
        "5' ends the mapping calls internal that flucut calls terminal"),
    "internal_5p_not_located": (
        ["5p_internal_measured_flucut_not_located"], ["5p_internal_measured"],
        "5' ends the mapping calls internal that flucut leaves not "
        "located"),
    "internal_5p_no_primer": (
        ["5p_internal_measured_flucut_no_primer"], ["5p_internal_measured"],
        "5' ends the mapping calls internal where flucut finds no primer"),
    "terminal_5p_confirmed": (["5p_terminal_confirmed"], ["5p_terminal_called"],
                              "5' ends flucut calls terminal that the "
                              "mapping places at the terminus"),
    "terminal_5p_found": (["5p_terminal_confirmed"], ["5p_terminal_measured"],
                          "5' ends the mapping calls terminal that flucut "
                          "calls terminal"),
    "internal_3p_confirmed": (
        ["3p_internal_confirmed"],
        ["3p_internal_confirmed", "3p_internal_called_mapping_terminal"],
        "as internal_5p_confirmed, 3' ends"),
    "internal_3p_found": (["3p_internal_confirmed"], ["3p_internal_measured"],
                          "as internal_5p_found, 3' ends"),
    "terminal_3p_found": (["3p_terminal_confirmed"], ["3p_terminal_measured"],
                          "as terminal_5p_found, 3' ends"),
    "position_5p_within_20": (["5p_within_20_bases"], ["5p_located_by_both"],
                              "5' ends located by both, at most 20 bases "
                              "apart"),
    "position_5p_exact": (["5p_exact_position"], ["5p_located_by_both"],
                          "5' ends located by both at the same base"),
    "position_3p_within_20": (["3p_within_20_bases"], ["3p_located_by_both"],
                              "3' ends located by both, at most 20 bases "
                              "apart"),
    "same_read_origin": (["amplicons_same_origin"], ["amplicons_compared"],
                         "amplicons compared read by read that are in the "
                         "same of the four read origins"),
    "same_amplicon_number": (["reads_same_amplicon_number"],
                             ["reads_written_mapped"],
                             "reads written by flucut that map, split "
                             "into the same number of amplicons"),
    "primer_bases_left": (["internal_primer_bases_left"],
                          ["internal_ends_trimmed"],
                          "internally primed ends trimmed by flucut where "
                          "primer bases remain"),
    "terminus_kept": (["terminal_terminus_kept"], ["terminal_ends_trimmed"],
                      "terminal ends trimmed by flucut where the conserved "
                      "terminus is kept"),
    "template_removed": (["internal_template_removed",
                          "terminal_template_removed"],
                         ["internal_ends_trimmed", "terminal_ends_trimmed"],
                         "trimmed ends where template bases were removed"),
}
# the origins compared (summaries.py), and internal at either end summed
MEASURED_ORIGINS = ORIGINS + ["internal"]


def class_counts(path: str) -> pd.DataFrame:
  """Per sample: the 4 x 4 counts of the amplicons compared, and the
  amplicons that are not influenza by the origin flucut gives them."""
  counts = read_frame(path, empty_is_missing=True)
  compared = counts[counts.mapping_origin.isin(ORIGINS)]
  wide = compared.pivot_table(index="sample_id",
                              columns=["flucut_origin", "mapping_origin"],
                              values="amplicons", aggfunc="sum",
                              fill_value=0)
  out = pd.DataFrame(index=wide.index)
  for origin in ORIGINS:
    said = wide.get(origin, pd.DataFrame(index=wide.index))
    truth = wide.xs(origin, axis=1, level="mapping_origin") \
        if origin in wide.columns.get_level_values("mapping_origin") \
        else pd.DataFrame(index=wide.index)
    hit = said.get(origin, 0)
    out[f"{origin}_called"] = said.sum(axis=1)
    out[f"{origin}_measured"] = truth.sum(axis=1)
    out[f"{origin}_both"] = hit
  for kind in ("called", "measured", "both"):    # 5' and 3' together
    out[f"internal_{kind}"] = out[f"internal_5p_{kind}"] + \
        out[f"internal_3p_{kind}"]
  # "internal": primed internally at either end (5' and 3' summed)
  parts = {"internal": ["internal_5p", "internal_3p"]}

  def cell(said, truth):
    total = pd.Series(0, index=wide.index)
    for a in parts.get(said, [said]):
      for b in parts.get(truth, [truth]):
        if (a, b) in wide.columns:
          total = total + wide[(a, b)]
    return total
  for said, truth in (("full", "deletion"), ("deletion", "full"),
                      ("full", "internal"), ("internal", "full"),
                      ("internal", "deletion"), ("deletion", "internal")):
    out[f"{said}_called_mapping_{truth}"] = cell(said, truth)
  foreign = counts[counts.mapping_origin.str.startswith("not influenza")
                   | counts.mapping_origin.eq("joined amplicon, not "
                                              "influenza")]
  by_call = foreign.pivot_table(index="sample_id", columns="flucut_origin",
                                values="amplicons", aggfunc="sum",
                                fill_value=0).reindex(columns=ORIGINS,
                                                      fill_value=0)
  out["not_influenza_written"] = by_call.sum(axis=1)
  out["not_influenza_called_full"] = by_call["full"]
  out["not_influenza_called_internal"] = by_call["internal_5p"] + \
      by_call["internal_3p"]
  out["not_influenza_called_deletion"] = by_call["deletion"]
  total = counts.pivot_table(index="sample_id", columns="flucut_origin",
                             values="amplicons", aggfunc="sum",
                             fill_value=0)
  out["full_class_all"] = total["full"]
  return out.fillna(0).astype(int).reset_index()


CLASS_MEASURES = {
    f"{o}_class_confirmed": ([f"{o}_both"], [f"{o}_called"],
                             f"amplicons flucut calls {o} that the mapping "
                             f"puts in the same origin")
    for o in MEASURED_ORIGINS} | {
    f"{o}_class_found": ([f"{o}_both"], [f"{o}_measured"],
                         f"amplicons the mapping calls {o} that flucut "
                         f"puts in the same origin")
    for o in MEASURED_ORIGINS} | {
    "deletion_called_full": (["full_called_mapping_deletion"],
                             ["deletion_measured"],
                             "amplicons with a deletion in the mapping that "
                             "flucut calls full template"),
    "full_called_deletion": (["deletion_called_mapping_full"],
                             ["full_measured"],
                             "full-template amplicons in the mapping that "
                             "flucut calls internal deletion"),
    "not_influenza_called_influenza": (
        ["not_influenza_called_full", "not_influenza_called_internal",
         "not_influenza_called_deletion"], ["not_influenza_written"],
        "amplicons that do not map to influenza which flucut puts in the "
        "full, internal or deletion class"),
    "full_class_not_influenza": (
        ["not_influenza_called_full"], ["full_class_all"],
        "amplicons flucut calls full template that do not map to "
        "influenza"),
}


def segment_measures(path: str) -> pd.DataFrame:
  seg = read_frame(path, empty_is_missing=True)
  seg["state_compared"] = seg.flucut_state.notna().astype(int)
  seg["segments_same_state"] = (
      seg.flucut_state == seg.measured_state).astype(int)
  seg["flucut_complete_mapping_not"] = (
      (seg.flucut_state == "complete")
      & (seg.measured_state != "complete")).astype(int)
  seg["mapping_complete_flucut_not"] = (
      (seg.measured_state == "complete")
      & (seg.flucut_state != "complete")
      & seg.flucut_state.notna()).astype(int)
  has = seg.main_length_flucut.notna() & (seg.complete_amplicons_mapping
                                          >= 20)
  seg["length_compared"] = has.astype(int)
  seg["segments_same_main_length"] = (
      has & ((seg.main_length_flucut - seg.main_length_mapping).abs()
             <= 10)).astype(int)
  seg["amplicons_flucut_compared"] = seg.complete_amplicons_flucut.where(
      has, 0)
  seg["amplicons_mapping_compared"] = seg.complete_amplicons_mapping.where(
      has, 0)
  out = seg.groupby("sample_id")[
      ["state_compared", "segments_same_state", "flucut_complete_mapping_not",
       "mapping_complete_flucut_not", "length_compared",
       "segments_same_main_length", "amplicons_flucut_compared",
       "amplicons_mapping_compared"]].sum().astype(int)
  ha = seg[seg.gene == "HA"].set_index("sample_id")
  out["ha_mean_depth"] = ha.measured_mean_depth
  out["ha_depth_difference"] = ha.depth_difference
  out["ha_correlation"] = ha.correlation
  out["ha_depth_in_other_band"] = ha.depth_in_other_band
  out["ha_deletion_share"] = ha.measured_deletion_share
  out["ha_deletion_depth_ratio"] = ha.deletion_depth_ratio
  weights = seg.dropna(subset=["depth_in_other_band"])
  weights = weights.assign(
      w=weights.depth_in_other_band * weights.measured_mean_depth)
  sums = weights.groupby("sample_id")[["w", "measured_mean_depth"]].sum()
  # mean over the segments, weighted by their depth (not their length)
  out["depth_in_other_band"] = sums.w / sums.measured_mean_depth
  return out.reset_index()


SEGMENT_MEASURES = {
    "same_segment_state": (["segments_same_state"], ["state_compared"],
                           "segments with the same state (complete, "
                           "partial, low depth, not found) in the flucut "
                           "report and by measured depth"),
    "same_main_length": (["segments_same_main_length"],
                         ["length_compared"],
                         "segments (20 or more complete amplicons) whose "
                         "most frequent amplicon length is the same within "
                         "10 bases"),
    "complete_amplicons_ratio": (["amplicons_flucut_compared"],
                                 ["amplicons_mapping_compared"],
                                 "complete amplicons counted by flucut over "
                                 "those counted by the mapping"),
}
MEASURES = END_MEASURES | CLASS_MEASURES | SEGMENT_MEASURES


def main(out: str) -> None:
  table = read_frame(f"{out}/samples.tsv", empty_is_missing=True)
  table = table.merge(class_counts(f"{out}/read_class_counts.tsv"),
                      on="sample_id", how="left")
  table = table.merge(segment_measures(f"{out}/segments.tsv"),
                      on="sample_id", how="left")
  sites = read_frame(f"{out}/site_agreement.tsv", empty_is_missing=True)
  table = table.merge(sites.rename(columns={
      "flucut_over_mapping": "site_reads_flucut_over_mapping",
      "log_correlation": "site_log_correlation"}), on="sample_id",
      how="left")
  listed, columns = [], {}
  for name, (num, den, meaning) in MEASURES.items():
    n, of = table[num].sum(axis=1), table[den].sum(axis=1)
    columns[name + "_n"], columns[name + "_of"] = n, of
    columns[name] = n / of.where(of > 0)
    listed.append({"measure": name, "meaning": meaning,
                   "numerator": " + ".join(num),
                   "denominator": " + ".join(den),
                   "values": "sample_measures.tsv"})
  listed += end_call_measures()
  table = pd.concat([table, pd.DataFrame(columns)], axis=1)
  table.to_csv(f"{out}/sample_measures.tsv", sep="\t", index=False,
               float_format="%.6g")
  pd.DataFrame(listed).to_csv(f"{out}/measures.tsv", sep="\t", index=False)
  print(f"{len(table)} samples, {len(listed)} measures written to {out}")


if __name__ == "__main__":
  if len(sys.argv) != 2:
    sys.exit(__doc__)
  main(sys.argv[1])
