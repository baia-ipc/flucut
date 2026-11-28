#!/usr/bin/env python3
"""
Agreement, precision and recall of the end calls as a function of the
terminal window, from the ends of end_calls/ (nothing is run again).

An end is terminal when it begins at most w template bases from the
conserved terminus, internal beyond; the calls are recomputed from the
distance each method measured. Ends either method does not locate, or
where it finds no primer, keep that call. Two settings are swept, for
w from 10 to 60:

- "both at w": both methods with the same window, so that what is left
  of the disagreement is not a difference of definition;
- "flucut as run": flucut's calls as written (window of 60 bases from
  the first base of its reference record, that is 47 to 59 template
  bases, depending on whether the record carries the terminus), the
  mapping at w. At w = 10 these are the published comparisons.

Usage:
    window_sweep.py <results_dir>

Writes, in window_sweep/: sweep.tsv (per setting, window, end and
measure: counts, pooled value with its run-bootstrap interval, median
over samples) and near_terminus.tsv (the ends the mapping places 11 to
60 bases from the terminus, by segment, distance and flucut's call).
"""

import sys

import numpy as np
import pandas as pd

from end_call_tables import (CLASSES, COMPARED, END_NAMES, MIN_CASES,
                             REPLICATES, SEED, load_ends, run_of, sample_ids)

WINDOWS = list(range(10, 61))
SETTINGS = ("both at w", "flucut as run")


def all_ends(results: str) -> pd.DataFrame:
    frames = []
    for sid in sample_ids():
        t = load_ends(results, sid)
        t = t[t.mapping.isin(COMPARED)]
        t = t.groupby(["end", "flucut", "flucut_distance", "mapping",
                       "mapping_distance"], dropna=False,
                      as_index=False).ends.sum()
        t.insert(0, "sample_id", sid)
        frames.append(t)
    return pd.concat(frames, ignore_index=True)


def at_window(call: pd.Series, distance: pd.Series, w: int) -> pd.Series:
    located = call.isin(CLASSES) & distance.notna()
    return call.where(~located, np.where(distance <= w, "terminal",
                                         "internal"))


def counts(t: pd.DataFrame, f: pd.Series, m: pd.Series) -> pd.DataFrame:
    """Per sample and end: the counts behind every measure."""
    n = t.ends
    columns = {"called_by_both": n * (f.isin(CLASSES) & m.isin(CLASSES)),
               "same_origin": n * (f.isin(CLASSES) & (f == m))}
    for cls in CLASSES:
        columns[f"{cls}_tp"] = n * ((f == cls) & (m == cls))
        columns[f"{cls}_called"] = n * (f == cls)
        columns[f"{cls}_called_primer_seen"] = n * ((f == cls) &
                                                    m.isin(CLASSES))
        columns[f"{cls}_measured"] = n * (m == cls)
    frame = pd.DataFrame(columns)
    frame["sample_id"], frame["end"] = t.sample_id, t.end
    return frame.groupby(["sample_id", "end"], as_index=False).sum()


MEASURES = {"same_origin": ("same_origin", "called_by_both")}
for _c in CLASSES:
    MEASURES[f"{_c}_precision"] = (f"{_c}_tp", f"{_c}_called")
    MEASURES[f"{_c}_precision_primer_seen"] = (f"{_c}_tp",
                                               f"{_c}_called_primer_seen")
    MEASURES[f"{_c}_recall"] = (f"{_c}_tp", f"{_c}_measured")


def summarise(per_sample: pd.DataFrame, setting: str, w: int,
              stream: int) -> list[dict]:
    rows = []
    for end in END_NAMES:
        s = per_sample[per_sample.end == end]
        runs = s.assign(run=s.sample_id.map(run_of)).groupby("run").sum(
            numeric_only=True)
        rng = np.random.default_rng(np.random.SeedSequence(
            [SEED, stream, END_NAMES.index(end)]))
        picks = rng.integers(0, len(runs), size=(REPLICATES, len(runs)))
        for name, (num, den) in MEASURES.items():
            k, n = s[num].sum(), s[den].sum()
            with np.errstate(invalid="ignore", divide="ignore"):
                boot = runs[num].to_numpy()[picks].sum(axis=1) / \
                    runs[den].to_numpy()[picks].sum(axis=1)
            shares = (s[num] / s[den])[s[den] >= MIN_CASES]
            rows.append({"setting": setting, "window": w, "end": end,
                         "measure": name, "count": int(k), "of": int(n),
                         "value": round(k / n, 6) if n else np.nan,
                         "run_bootstrap_low": round(float(
                             np.nanpercentile(boot, 2.5)), 6),
                         "run_bootstrap_high": round(float(
                             np.nanpercentile(boot, 97.5)), 6),
                         "median": round(float(shares.median()), 6),
                         "lowest": round(float(shares.min()), 6),
                         "samples_used": len(shares)})
    return rows


def near_terminus(t: pd.DataFrame) -> pd.DataFrame:
    near = t[(t.mapping == "internal") & (t.mapping_distance <= 60)]
    return near.groupby(["end", "segment", "mapping_distance", "flucut"],
                        as_index=False).ends.sum()


def main(results: str) -> None:
    t = all_ends(results)
    rows = []
    for w in WINDOWS:
        m = at_window(t.mapping, t.mapping_distance, w)
        for stream, setting in enumerate(SETTINGS, 1):
            f = at_window(t.flucut, t.flucut_distance, w) \
                if setting == "both at w" else t.flucut
            # the same resampled runs at every window of a setting
            rows += summarise(counts(t, f, m), setting, w, stream)
    out = f"{results}/window_sweep"
    pd.DataFrame(rows).to_csv(f"{out}/sweep.tsv", sep="\t", index=False)
    frames = []
    for sid in sample_ids():
        e = load_ends(results, sid)
        frames.append(e[e.mapping.isin(COMPARED)])
    near = near_terminus(pd.concat(frames, ignore_index=True))
    near["mapping_distance"] = near.mapping_distance.astype(int)
    near.to_csv(f"{out}/near_terminus.tsv", sep="\t", index=False)
    print(f"window sweep written to {out}")


if __name__ == "__main__":
    if len(sys.argv) != 2:
        sys.exit(__doc__)
    main(sys.argv[1])
