"""Detection counts and medians over a group of samples (rows of the
table of all samples)."""

import pandas as pd


def _number(column: pd.Series) -> pd.Series:
  return pd.to_numeric(column, errors="coerce")


def counts(group: pd.DataFrame) -> dict:
  at_junction = group["flucut_deletion_reads_at_junction"]
  share = _number(group["dipscan_delvg_share"])
  dipscan_error = pd.concat([_number(group["dipscan_start_error"]),
               _number(group["dipscan_end_error"])]).abs()
  flucut_error = pd.concat([_number(group["flucut_gap_start_error"]),
               _number(group["flucut_gap_end_error"])]).abs()
  return {
    "samples": len(group),
    "dipscan_detected": int((group["dipscan_detected"] == "yes").sum()),
    "dipscan_other_selected":
      int((group["dipscan_other_selected"] != "").sum()),
    "flucut_1_or_more_reads": int((at_junction >= 1).sum()),
    "flucut_10_or_more_reads": int((at_junction >= 10).sum()),
    "flucut_100_or_more_reads": int((at_junction >= 100).sum()),
    "dipscan_junction_reads_median":
      group["dipscan_junction_reads"].median(),
    "flucut_reads_at_junction_median": at_junction.median(),
    "flucut_deletion_reads_elsewhere_max":
      int(group["flucut_deletion_reads_elsewhere"].max()),
    "flucut_deletion_reads_elsewhere_sum":
      int(group["flucut_deletion_reads_elsewhere"].sum()),
    "dipscan_delvg_share_median": round(share.median(), 3),
    "dipscan_delvg_share_error_median": round(
      (share - group["delvg_read_share"]).abs().median(), 3),
    "dipscan_position_error_max": dipscan_error.max(),
    "flucut_gap_error_max": flucut_error.max(),
    "flucut_reads_with_primer_share_mean":
      round(group["flucut_reads_with_primer_share"].mean(), 4),
    "flucut_internal_share_mean":
      round(group["flucut_internal_share"].mean(), 4),
  }
