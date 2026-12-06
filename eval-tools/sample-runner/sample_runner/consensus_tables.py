"""The per-sample tables of the whole-genome comparison, collected.

Reads the consensus directory of each sample (consensus_dir of the
samples table, default <output-dir>/<sample>/consensus/; written by
consensus_changes.py) and builds the tables over the samples:

  consensus_changes.tsv    every changed position of every sample
  consensus_by_sample.tsv  one row per sample and pair
  consensus_by_segment.tsv one row per pair and segment
  consensus_segments.tsv   one row per sample, pair and segment
  consensus_markers.tsv    one row per sample, pair and marker
  consensus_marker_summary.tsv  one row per pair and marker
  consensus_marker_reads.tsv  the residues the reads carry at each
                           marker, per sample and run
"""

import os

import pandas as pd

CLASSES = ["base_changed", "mixed_changed", "low_depth", "segment_end",
           "long_gap", "plain_only"]


COUNTS = CLASSES + ["substitutions", "segment", "changed_positions",
                    "length_before", "length_after", "reads"]


def numbers(frame: pd.DataFrame) -> pd.DataFrame:
    """The count columns as numbers: a segment that was not compared
    leaves them empty."""
    for column in frame.columns:
        if column in COUNTS:
            frame[column] = pd.to_numeric(frame[column],
                                          errors="coerce").fillna(0) \
                .astype(int)
    return frame


def read_sample_tables(directories: list[str],
                       name: str) -> pd.DataFrame:
    """<name>.tsv of every sample directory that has it, in the order of
    the list."""
    frames = []
    for directory in directories:
        path = os.path.join(directory, f"{name}.tsv")
        if os.path.exists(path):
            frame = pd.read_csv(path, sep="\t", dtype={"sample_id": str},
                                keep_default_na=False)
            if len(frame):
                frames.append(frame)
    if not frames:
        return pd.DataFrame()
    return numbers(pd.concat(frames, ignore_index=True))


def on_marker(changes: pd.DataFrame) -> pd.Series:
    return changes.markers.astype(str).str.len() > 0


def by_sample(changes: pd.DataFrame, segments: pd.DataFrame,
              markers: pd.DataFrame) -> pd.DataFrame:
    """One row per sample and pair: the segments compared, the changed
    positions, on a marker and off it, and what became of the markers
    of the sample."""
    rows = []
    compared = segments[segments.status.str.startswith("compared")]
    for (sid, pair), seg in compared.groupby(["sample_id", "pair"]):
        c = changes[(changes.sample_id == sid) & (changes.pair == pair)]
        marker = on_marker(c) if len(c) else pd.Series(dtype=bool)
        rows.append({
            "sample_id": sid, "pair": pair,
            "segments_compared": len(seg),
            "segments_not_compared": int(
                (~segments[(segments.sample_id == sid)
                           & (segments.pair == pair)].status
                 .str.startswith("compared")).sum()),
            "changed_positions": len(c),
            "base_changed": int((c["class"] == "base_changed").sum()),
            "substitutions": int(seg.substitutions.sum()),
            "mixed_changed": int((c["class"] == "mixed_changed").sum()),
            "on_marker": int(marker.sum()) if len(c) else 0,
            "segments_with_a_change": int(c.segment.nunique()),
            "low_depth": int(seg.low_depth.sum()),
            "long_gap": int(seg.long_gap.sum()),
            "segment_end": int(seg.segment_end.sum()),
            "corrected": int((c.get("verdict") == "corrected").sum())
            if "verdict" in c else 0,
            "cost": int((c.get("verdict") == "cost").sum())
            if "verdict" in c else 0} | marker_counts(markers, sid, pair))
    return pd.DataFrame(rows).sort_values(["pair", "sample_id"],
                                          ignore_index=True)


def marker_counts(markers: pd.DataFrame, sid: str, pair: str) -> dict:
    """What became of the markers of one sample: how many are read on
    both sides, how many change their value, and which do."""
    if not len(markers):
        return {}
    g = markers[(markers.sample_id == sid) & (markers.pair == pair)]
    readable = {side: (g[f"status_{side}"] == "ok")
                & readable_value(g[f"value_{side}"])
                for side in ("before", "after")}
    read = g[readable["before"] & readable["after"]]
    changed = read[read.value_changed == "yes"]
    return {"markers_read_in_both": len(read),
            "markers_changed": len(changed),
            "markers_changed_names": ",".join(sorted(changed.marker)),
            "markers_attention_lost": int(((read.attention_before == "yes")
                                           & (read.attention_after != "yes")
                                           ).sum()),
            "markers_attention_gained": int(((read.attention_before != "yes")
                                             & (read.attention_after == "yes")
                                             ).sum())}


def by_segment(changes: pd.DataFrame, segments: pd.DataFrame) -> pd.DataFrame:
    """One row per pair and segment, over all samples."""
    rows = []
    compared = segments[segments.status.str.startswith("compared")]
    for (pair, n), seg in compared.groupby(["pair", "segment"]):
        c = changes[(changes.pair == pair) & (changes.segment == n)]
        marker = on_marker(c) if len(c) else pd.Series(dtype=bool)
        base = c[c["class"] == "base_changed"]
        rows.append({
            "pair": pair, "segment": n,
            "gene": seg.gene.iloc[0], "samples": seg.sample_id.nunique(),
            "changed_positions": len(c),
            "base_changed": len(base),
            "substitutions": int(seg.substitutions.sum()),
            "indels": int((base.kind == "indel").sum()),
            "mixed_changed": int((c["class"] == "mixed_changed").sum()),
            "on_marker": int(marker.sum()) if len(c) else 0,
            "off_marker": int((~marker).sum()) if len(c) else 0,
            "samples_with_a_change": int(c.sample_id.nunique()),
            "missense": int((c.effect == "missense").sum()),
            "nonsense": int((c.effect == "nonsense").sum()),
            "synonymous": int((c.effect == "synonymous").sum()),
            "corrected": int((c.get("verdict") == "corrected").sum())
            if "verdict" in c else 0,
            "cost": int((c.get("verdict") == "cost").sum())
            if "verdict" in c else 0})
    return pd.DataFrame(rows).sort_values(["pair", "segment"],
                                          ignore_index=True)


def readable_value(values: pd.Series) -> pd.Series:
    """Whether a marker value says anything: it is not empty and not
    every residue of it is masked (X)."""
    text = values.astype(str)
    return (text != "") & (text.str.replace("[", "", regex=False)
                           .str.replace("]", "", regex=False)
                           .str.replace("/", "", regex=False)
                           .str.strip("X") != "")


def mark_readable(markers: pd.DataFrame) -> pd.DataFrame:
    """Add read_in_both to the marker rows: whether the marker says
    something on both sides, so that a value which only became readable
    is not taken for a changed residue. value_changed alone compares the
    two values as they stand, and a window masked with N on one side
    differs from every value on the other."""
    if not len(markers):
        return markers
    out = markers.copy()
    out["read_in_both"] = [
        "yes" if both else "no" for both in
        ((out.status_before == "ok") & readable_value(out.value_before)
         & (out.status_after == "ok") & readable_value(out.value_after))]
    return out


def marker_summary(markers: pd.DataFrame) -> pd.DataFrame:
    """One row per pair and marker: in how many samples it is read, how
    often its value changes and how often a value worth a look appears
    or disappears.

    A marker whose anchor is not found, or whose window is masked with
    N, has no value: becoming readable (or ceasing to be) is counted
    apart from a changed value, and the value changes are counted only
    among the samples in which the marker is read on both sides."""
    rows = []
    for (pair, name), g in markers.groupby(["pair", "marker"]):
        readable = {side: (g[f"status_{side}"] == "ok")
                    & readable_value(g[f"value_{side}"])
                    for side in ("before", "after")}
        read = g[readable["before"] & readable["after"]]
        rows.append({
            "pair": pair, "marker": name,
            "segment": int(g.segment.iloc[0]),
            "samples": len(g), "read_in_both": len(read),
            "read_only_after": int((~readable["before"]
                                    & readable["after"]).sum()),
            "read_only_before": int((readable["before"]
                                     & ~readable["after"]).sum()),
            "read_in_neither": int((~readable["before"]
                                    & ~readable["after"]).sum()),
            "value_changed": int((read.value_changed == "yes").sum()),
            "attention_before": int((read.attention_before == "yes").sum()),
            "attention_after": int((read.attention_after == "yes").sum()),
            "attention_changed": int((read.attention_changed == "yes").sum()),
            "attention_lost": int(((read.attention_before == "yes")
                                   & (read.attention_after != "yes")).sum()),
            "attention_gained": int(((read.attention_before != "yes")
                                     & (read.attention_after == "yes")).sum()),
            "anchor_in_consensus_before": int(
                (g.anchor_before == "yes").sum()),
            "anchor_in_consensus_after": int(
                (g.anchor_after == "yes").sum()),
            "samples_with_a_changed_position": int(
                (g.changed_positions > 0).sum())})
    return pd.DataFrame(rows).sort_values(["pair", "segment", "marker"],
                                          ignore_index=True)
