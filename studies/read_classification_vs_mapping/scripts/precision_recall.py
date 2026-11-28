#!/usr/bin/env python3
"""
Precision, recall and F1 of flucut's end calls (terminal, internal; 5'
and 3' ends) against the mapping, over all ends the mapping compares,
an end flucut leaves not located counting as missed (definitions in
end_call_tables.py). With intervals:

- a Wilson interval, which treats every end as independent and is
  therefore far too narrow: ends of one sample, and samples of one run,
  share their library, flow cell and basecalling;
- a bootstrap over the 37 runs (the samples of a run resampled
  together), which is the interval to quote.

Strata: all samples and each chemistry, from the counts of the mapping
summaries (end_origin_counts.tsv); each segment, from the ends
recomputed from the per-read tables (end_calls/), with the recomputed
total beside them for comparison.

Usage:
    precision_recall.py <results_dir>

Writes, in precision_recall/: pooled.tsv (one row per stratum, end and
class), per_sample.tsv (one row per sample, segment, end and class),
per_run.tsv (the same pooled per run, all segments), same_origin.tsv
(the share of jointly classified ends with the same call, with its
intervals) and confusion_matrix.tsv (the condensed cross-table of the
end calls, pooled).
"""

import os
import sys

import numpy as np
import pandas as pd

from end_call_tables import (CLASSES, COMPARED, END_NAMES, MIN_CASES,
                             REPLICATES, SEED, class_counts, load_ends,
                             run_bootstrap, run_of, sample_ids, scores,
                             wilson)
from summaries import read_table

COUNTS = ["tp", "fp_other_origin", "fp_no_primer", "fn", "fn_other_origin",
          "fn_not_located", "fn_no_primer"]
SEGMENTS = ["PB2", "PB1", "PA", "HA", "NP", "NA", "M", "NS"]
CHEMISTRIES = ["R10", "R9", "not recorded"]
FLUCUT_CALLS = ["terminal", "internal", "not located", "no primer"]


def stored_table(results: str) -> pd.DataFrame:
    table = read_table(f"{results}/end_origin_counts.tsv")
    table["segment"] = "all"
    return table


def recomputed_table(results: str) -> pd.DataFrame:
    frames = []
    for sid in sample_ids():
        t = load_ends(results, sid)
        t = t.groupby(["end", "segment", "flucut", "mapping"],
                      as_index=False).ends.sum()
        t.insert(0, "sample_id", sid)
        frames.append(t)
    return pd.concat(frames, ignore_index=True)


def per_unit(table: pd.DataFrame, keys: list[str]) -> pd.DataFrame:
    """Counts of each end and class, per group of `keys`."""
    rows = []
    for key, group in table.groupby(keys, sort=True):
        key = key if isinstance(key, tuple) else (key,)
        for end in END_NAMES:
            for cls in CLASSES:
                row = dict(zip(keys, key), end=end, **{"class": cls})
                row.update(class_counts(group, end, cls))
                rows.append(row)
    return pd.DataFrame(rows)


def with_scores(table: pd.DataFrame) -> pd.DataFrame:
    s = scores({k: table[k].to_numpy() for k in COUNTS})
    out = table.copy()
    for name, values in s.items():
        out[name] = np.round(values, 6)
    # per-sample shares over fewer than MIN_CASES cases are not used
    out["precision_cases"] = out.tp + out.fp_other_origin + out.fp_no_primer
    out["recall_cases"] = out.tp + out.fn
    return out


def pooled_row(samples: pd.DataFrame, meta: dict, stream: int) -> dict:
    """One stratum, end and class: counts summed over its samples,
    scores, intervals and the spread over samples and runs."""
    total = samples[COUNTS].sum()
    row = dict(meta, samples=samples.sample_id.nunique(),
               runs=samples.sample_id.map(run_of).nunique(),
               **{k: int(total[k]) for k in COUNTS})
    s = scores(total)
    row.update({k: round(float(v), 6) for k, v in s.items()})
    for name, k, n in (("precision", total.tp,
                        total.tp + total.fp_other_origin + total.fp_no_primer),
                       ("recall", total.tp, total.tp + total.fn)):
        lo, hi = wilson(k, n)
        row[name + "_wilson_low"], row[name + "_wilson_high"] = \
            round(lo, 6), round(hi, 6)
    per_run = samples.assign(run=samples.sample_id.map(run_of)).groupby(
        "run")[COUNTS].sum()
    row.update({k: round(float(v), 6)
                for k, v in run_bootstrap(per_run, stream).items()})
    scored = with_scores(samples)
    for name, cases in (("precision", "precision_cases"),
                        ("recall", "recall_cases"), ("f1", "recall_cases")):
        v = scored.loc[scored[cases] >= MIN_CASES, name].dropna()
        row[f"{name}_samples_used"] = len(v)
        row[f"{name}_median"] = round(float(v.median()), 6) if len(v) \
            else np.nan
        row[f"{name}_lowest"] = round(float(v.min()), 6) if len(v) else np.nan
        row[f"{name}_highest"] = round(float(v.max()), 6) if len(v) \
            else np.nan
    runs = with_scores(per_run.reset_index())
    v = runs.loc[runs.recall_cases >= MIN_CASES, "recall"].dropna()
    row["recall_run_median"] = round(float(v.median()), 6) if len(v) \
        else np.nan
    row["recall_run_lowest"] = round(float(v.min()), 6) if len(v) else np.nan
    return row


def pooled_table(stored: pd.DataFrame, recomputed: pd.DataFrame,
                 chemistry: dict) -> pd.DataFrame:
    by_sample = per_unit(stored, ["sample_id"])
    by_sample["chemistry"] = by_sample.sample_id.map(chemistry)
    seg = per_unit(recomputed, ["sample_id", "segment"])
    seg = seg[seg.segment.isin(SEGMENTS)]
    whole = per_unit(recomputed.assign(segment="all"),
                     ["sample_id", "segment"])
    strata = [("all samples", "all", by_sample)]
    strata += [("chemistry", c, by_sample[by_sample.chemistry == c])
               for c in CHEMISTRIES]
    strata += [("recomputed, all segments", "all", whole)]
    strata += [("segment", g, seg[seg.segment == g]) for g in SEGMENTS]
    rows, stream = [], 0
    for kind, name, table in strata:
        for end in END_NAMES:
            for cls in CLASSES:
                stream += 1
                part = table[(table.end == end) & (table["class"] == cls)]
                rows.append(pooled_row(part, {"stratum": kind, "group": name,
                                              "end": end, "class": cls},
                                       stream))
    return pd.DataFrame(rows)


def same_origin(stored: pd.DataFrame, chemistry: dict) -> pd.DataFrame:
    """Ends called terminal or internal by both, with the same call:
    pooled, with Wilson and run-bootstrap intervals."""
    called = stored[stored.flucut.isin(CLASSES)
                    & stored.mapping.isin(CLASSES)]
    per_sample = called.assign(agree=np.where(
        called.flucut == called.mapping, called.ends, 0)).groupby(
        ["sample_id", "end"], as_index=False)[["agree", "ends"]].sum()
    rows = []
    groups = [("all samples", "all", per_sample)] + [
        ("chemistry", c, per_sample[per_sample.sample_id.map(chemistry) == c])
        for c in CHEMISTRIES]
    rng_stream = 1000
    for kind, name, table in groups:
        for end in ("both",) + END_NAMES:
            t = table if end == "both" else table[table.end == end]
            t = t.groupby("sample_id", as_index=False)[["agree", "ends"]].sum()
            k, n = t.agree.sum(), t.ends.sum()
            lo, hi = wilson(k, n)
            runs = t.assign(run=t.sample_id.map(run_of)).groupby("run")[
                ["agree", "ends"]].sum().to_numpy()
            rng_stream += 1
            rng = np.random.default_rng(np.random.SeedSequence(
                [SEED, rng_stream]))
            picks = rng.integers(0, len(runs), size=(REPLICATES, len(runs)))
            boot = runs[picks].sum(axis=1)
            share = boot[:, 0] / boot[:, 1]
            shares = (t.agree / t.ends)[t.ends >= MIN_CASES]
            rows.append({"stratum": kind, "group": name, "end": end,
                         "agree": int(k), "called_by_both": int(n),
                         "share": round(k / n, 6),
                         "wilson_low": round(lo, 6),
                         "wilson_high": round(hi, 6),
                         "run_bootstrap_low": round(float(
                             np.percentile(share, 2.5)), 6),
                         "run_bootstrap_high": round(float(
                             np.percentile(share, 97.5)), 6),
                         "median": round(float(shares.median()), 6),
                         "lowest": round(float(shares.min()), 6),
                         "samples": len(t)})
    return pd.DataFrame(rows)


def mapping_column(mapping: str) -> str:
    if mapping in COMPARED:
        return mapping
    if mapping.startswith("unmapped"):
        return "not influenza"
    return "parts and amplicons differ"


def confusion_matrix(stored: pd.DataFrame) -> pd.DataFrame:
    t = stored.assign(column=stored.mapping.map(mapping_column))
    wide = t.pivot_table(index=["end", "flucut"], columns="column",
                         values="ends", aggfunc="sum", fill_value=0)
    columns = ["terminal", "internal", "no primer",
               "parts and amplicons differ", "not influenza"]
    wide = wide[columns]
    wide["all"] = wide.sum(axis=1)
    order = [(e, c) for e in END_NAMES for c in FLUCUT_CALLS]
    return wide.reindex(order).reset_index()


def main(results: str) -> None:
    out = f"{results}/precision_recall"
    os.makedirs(out, exist_ok=True)
    samples = read_table(f"{results}/samples.tsv")
    chemistry = dict(zip(samples.sample_id, samples.chemistry))
    stored = stored_table(results)
    recomputed = recomputed_table(results)

    pooled_table(stored, recomputed, chemistry).to_csv(
        f"{out}/pooled.tsv", sep="\t", index=False)
    same_origin(stored, chemistry).to_csv(f"{out}/same_origin.tsv",
                                          sep="\t", index=False)
    confusion_matrix(stored).to_csv(f"{out}/confusion_matrix.tsv", sep="\t",
                                    index=False)

    by_sample = with_scores(per_unit(stored, ["sample_id", "segment"]))
    seg = with_scores(per_unit(recomputed, ["sample_id", "segment"]))
    seg = seg[seg.segment.isin(SEGMENTS)]
    table = pd.concat([by_sample, seg], ignore_index=True)
    table.insert(1, "run", table.sample_id.map(run_of))
    table.insert(2, "chemistry", table.sample_id.map(chemistry))
    table["segment"] = pd.Categorical(table.segment, ["all"] + SEGMENTS)
    order = {sid: i for i, sid in enumerate(samples.sample_id)}
    table = table.sort_values(["sample_id", "segment", "end", "class"],
                              key=lambda c: c.map(order)
                              if c.name == "sample_id" else c)
    table.to_csv(f"{out}/per_sample.tsv", sep="\t", index=False)

    runs = by_sample.assign(run=by_sample.sample_id.map(run_of)).groupby(
        ["run", "end", "class"], as_index=False)[COUNTS].sum()
    runs = with_scores(runs)
    per_run = samples.sample_id.map(run_of).value_counts()
    runs.insert(1, "samples", runs.run.map(per_run))
    runs.to_csv(f"{out}/per_run.tsv", sep="\t", index=False)
    print(f"precision and recall written to {out}")


if __name__ == "__main__":
    if len(sys.argv) != 2:
        sys.exit(__doc__)
    main(sys.argv[1])
