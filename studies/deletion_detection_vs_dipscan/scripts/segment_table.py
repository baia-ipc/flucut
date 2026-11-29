"""Per segment of one sample: what DIPScan and flucut report about
deletions, next to the simulated deletion."""

from collections import Counter

import pandas as pd

import dipscan_outputs as dipscan
import flucut_outputs as flucut
from truth import Deletion


def _join(values) -> str:
  return ";".join(str(v) for v in values)


def _dipscan_columns(dipscan_dir: str, name: str, ref: str,
          wanted, selected: pd.DataFrame,
          every: pd.DataFrame) -> dict:
  """<wanted>(segment, positions) tells the junctions compared in
    detail: the simulated one, or else every selected one."""
  sel = selected[selected["Segment"] == ref]
  is_wanted = sel["Positions"].map(lambda p: wanted(ref, p)).astype(bool)
  hit, other = sel[is_wanted], sel[~is_wanted]
  found = every[every["Segment"] == ref]
  found = found[found["Positions"].map(lambda p: wanted(ref, p))
         .astype(bool)]
  shares = []
  for row in hit.itertuples():
    first, last = (int(x) for x in row.Positions.split("-"))
    for position in (first, last + 1):
      across = dipscan.reads_across(dipscan_dir, name, ref, position)
      n = row.nb_skipped_regions
      shares.append(f"{n / (n + across):.4f}")
  return {
    "dipscan_selected": _join(hit["Positions"]),
    "dipscan_selected_junction_reads":
      int(hit["nb_skipped_regions"].sum()),
    "dipscan_delvg_share":
      round(hit["estimated_dip_freq"].sum(), 4) if len(hit) else "",
    "dipscan_other_selected": _join(other["Positions"]),
    "dipscan_junction_reads": int(found["nb_skipped_regions"].sum()),
    "junction_share_of_reads_at_breakpoints": _join(shares),
  }


def segment_table(sample: str, name: str, dipscan_dir: str, summary: dict,
         deletion_reads: Counter, deletion: Deletion | None,
         delvg_share: str) -> pd.DataFrame:
  """<name>: the sample's name in DIPScan's run; <deletion_reads>: the
  flucut deletion reads by (reference, junction of their alignment in
  DIPScan's BAM)."""
  selected = dipscan.breakpoints(dipscan_dir, name, "selected")
  every = dipscan.breakpoints(dipscan_dir, name, "all")
  mapped = dipscan.mapped_reads(dipscan_dir, name)
  chosen = set(zip(selected["Segment"], selected["Positions"]))

  def wanted(ref: str, positions: str) -> bool:
    if deletion is None:
      return (ref, positions) in chosen
    return deletion.matches(ref, positions)

  rows = []
  for seg in flucut.segments(summary).itertuples():
    ref = seg.reference
    simulated = deletion is not None and deletion.segment == ref
    here = {j: n for (r, j), n in deletion_reads.items() if r == ref}
    row = {
      "sample": sample, "segment": ref,
      "simulated_deletion": deletion.positions if simulated else "",
      "simulated_delvg_read_share": delvg_share if simulated else "",
      "dipscan_mapped_reads": mapped.get(ref, 0),
    }
    row.update(_dipscan_columns(dipscan_dir, name, ref, wanted,
                  selected, every))
    row.update({
      "flucut_deletion_share_of_depth": seg.deletion,
      "flucut_deletion_gap": flucut.deletion_gap(summary, ref),
      "flucut_gap_resolution": flucut.bin_width(summary, ref),
      "flucut_deletion_reads_aligned_here": sum(here.values()),
      "flucut_deletion_reads_at_junction":
        sum(n for j, n in here.items() if wanted(ref, j)),
      "flucut_internal_share_of_depth": seg.internal,
    })
    rows.append(row)
  return pd.DataFrame(rows)
