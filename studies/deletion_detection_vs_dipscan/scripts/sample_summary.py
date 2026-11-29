"""One row per sample from its tables: the simulated deletion and what
each tool reports about it."""

import os

import pandas as pd

from truth import Deletion


# the gap in the depth of flucut's deletion reads is compared to the
# simulated deletion only with this many reads at its junction
MIN_GAP_READS = 10


def _read(folder: str, name: str) -> pd.DataFrame:
  return pd.read_csv(os.path.join(folder, name), sep="\t",
           keep_default_na=False)


def _bounds(positions: str) -> tuple[int, int] | None:
  if not positions or ";" in positions:
    return None
  first, last = positions.split("-")
  return int(first), int(last)


def _errors(found: str, deletion: Deletion, prefix: str) -> dict:
  bounds = _bounds(found)
  if bounds is None:
    return {f"{prefix}_start_error": "", f"{prefix}_end_error": ""}
  return {f"{prefix}_start_error": bounds[0] - deletion.first,
      f"{prefix}_end_error": bounds[1] - deletion.last}


def dipscan_status(dipscan_dir: str, name: str) -> str:
  path = os.path.join(dipscan_dir, "04_breakpoints", f"status_{name}.tsv")
  return str(pd.read_csv(path, sep="\t").iloc[0]["DIPScan_status"])


def sample_summary(row: pd.Series, deletion: Deletion, tables: str) -> dict:
  """<row>: the sample in the samples table; <tables>: the folder of
  its tables."""
  sample = row["sample"]
  segments = _read(tables, "segments.tsv")
  here = segments[segments["segment"] == deletion.segment].iloc[0]
  others = segments[segments["segment"] != deletion.segment]
  cross = _read(tables, "junction_reads.tsv").set_index(
    "alignment_in_dipscan_bam")
  classes = _read(tables, "flucut_read_classes.tsv")
  reads = _read(tables, "reads_description.tsv")
  junction = cross.loc["deletion junction"]
  false_selected = [f"{s}:{p}" for s, p in zip(
    segments["segment"], segments["dipscan_other_selected"]) if p]
  written = int(classes["reads_out"].sum())
  with_primer = int(classes["both_ends"].sum() + classes["one_end"].sum())
  out = {
    "sample": sample, "label": row["label"], "genome": row["genome"],
    "delvg_read_share": float(row["delvg_read_share"]),
    "segment": deletion.segment,
    "simulated_deletion": deletion.positions,
    "deletion_length": deletion.length,
    "coordinates": deletion.coordinates,
    "substitutions": deletion.substitutions,
    "read_pairs": int(reads["reads"].iloc[0]),
    "reads_with_exact_terminus": int(
      reads.filter(like="_anywhere").to_numpy().sum()),
    "dipscan_detected": "yes" if here["dipscan_selected"] else "no",
    "dipscan_status": dipscan_status(row["dipscan_dir"], row["label"]),
    "dipscan_deletion": here["dipscan_selected"],
    **_errors(here["dipscan_selected"], deletion, "dipscan"),
    "dipscan_junction_reads": int(here["dipscan_junction_reads"]),
    "dipscan_delvg_share": here["dipscan_delvg_share"],
    "dipscan_other_selected": ";".join(false_selected),
    "flucut_deletion_reads": int(classes["out_deletion"].sum()),
    "flucut_deletion_reads_at_junction":
      int(here["flucut_deletion_reads_at_junction"]),
    "flucut_deletion_share_of_depth":
      here["flucut_deletion_share_of_depth"],
    "flucut_deletion_share_of_depth_other_segments_max":
      others["flucut_deletion_share_of_depth"].max(),
    "flucut_deletion_gap": here["flucut_deletion_gap"],
    **_errors(here["flucut_deletion_gap"] if int(
      here["flucut_deletion_reads_at_junction"]) >= MIN_GAP_READS
      else "", deletion, "flucut_gap"),
    "flucut_gap_resolution": int(here["flucut_gap_resolution"]),
    "junction_reads_in_dipscan_bam": int(junction.sum()),
    "of_them_flucut_deletion": int(junction["deletion"]),
    "of_them_flucut_internal": int(junction["internal"]),
    "of_them_flucut_other": int(junction["other"] + junction["full"]),
    "flucut_reads_written": written,
    "flucut_reads_with_primer": with_primer,
    "flucut_reads_with_primer_share": round(with_primer / written, 4),
    "flucut_internal_reads": int(classes["out_internal"].sum()),
    "flucut_internal_share":
      round(classes["out_internal"].sum() / written, 4),
  }
  out["flucut_deletion_reads_elsewhere"] = (
    out["flucut_deletion_reads"]
    - out["flucut_deletion_reads_at_junction"])
  return out
