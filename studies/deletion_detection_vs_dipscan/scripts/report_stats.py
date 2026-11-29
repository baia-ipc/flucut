"""Numbers stated in the report, computed from the tables."""

from report_data import number, simulated


def dataset_stats(table) -> dict:
  """Counts over the samples of one simulated subset."""
  truth = table[table["in_truth_table"] == "yes"]
  positive = truth[truth["delvg_read_share"] > 0]
  negative = table[table["delvg_read_share"] == 0]
  found = positive[positive["dipscan_detected"] == "yes"]
  junction = positive["junction_reads_in_dipscan_bam"].sum()
  estimate = number(found["dipscan_delvg_share"])
  errors = [number(found[c]).abs().max()
       for c in ("dipscan_start_error", "dipscan_end_error")]
  gap = [number(positive[c]).abs().max()
     for c in ("flucut_gap_start_error", "flucut_gap_end_error")]
  return {
    "samples": len(table), "genomes": table["genome"].nunique(),
    "read_pairs": int(table["read_pairs"].median()),
    "positives": len(positive), "negatives": len(negative),
    "dipscan_found": len(found),
    "flucut_1": int((positive["flucut_deletion_reads_at_junction"] >= 1).sum()),
    "flucut_10":
      int((positive["flucut_deletion_reads_at_junction"] >= 10).sum()),
    "dipscan_false": int((table["dipscan_other_selected"] != "").sum()),
    "dipscan_false_negatives":
      int((negative["dipscan_detected"] == "yes").sum()
        + (negative["dipscan_other_selected"] != "").sum()),
    "flucut_elsewhere_samples":
      int((table["flucut_deletion_reads_elsewhere"] > 0).sum()),
    "flucut_elsewhere_max":
      int(table["flucut_deletion_reads_elsewhere"].max()),
    "flucut_negative_reads": int(negative["flucut_deletion_reads"].sum()),
    "dipscan_position_error": max(errors) if len(found) else float("nan"),
    "flucut_gap_error": max(gap),
    "estimate_error": (estimate - found["delvg_read_share"]).abs().median(),
    "estimate_over": int((estimate > found["delvg_read_share"]).sum()),
    "junction_reads": int(junction),
    "junction_deletion":
      positive["of_them_flucut_deletion"].sum() / max(junction, 1),
    "primer_share": table["flucut_reads_with_primer_share"].mean(),
    "primer_min": table["flucut_reads_with_primer_share"].min(),
    "primer_max": table["flucut_reads_with_primer_share"].max(),
    "internal_share": table["flucut_internal_share"].mean(),
    "exact_termini": int(table["reads_with_exact_terminus"].sum()),
  }


def stats(data: dict) -> dict[str, dict]:
  return {name: dataset_stats(table)
      for name, table in simulated(data).items()}
