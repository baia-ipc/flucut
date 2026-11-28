#!/usr/bin/env python3
"""
The counts behind the agreement measures, one row per sample and pair
of calls: the origin of each amplicon end (flucut call against mapping
call) and the class of each amplicon (flucut category against mapping
category). Pooled tables over all samples are written beside them.

Usage:
    count_tables.py <results_dir>

Writes end_origin_counts.tsv, end_origin_pooled.tsv,
read_class_counts.tsv, read_class_pooled.tsv and
read_origin_pooled.tsv.
"""

import sys

import pandas as pd

from summaries import (ENDS, FLUCUT_ORIGIN, MEASURED_ORIGIN, ORIGINS,
                       load_summaries)

END_CALLS = {"terminal": "terminal", "internal": "internal",
             "unknown": "not located", "no primer": "no primer"}


def mapping_outcome(truth: str) -> str:
    """The four read origins, or why the amplicon was not compared."""
    if truth in MEASURED_ORIGIN:
        return MEASURED_ORIGIN[truth]
    if truth.startswith("unmapped: "):
        return "not influenza: " + truth[10:].replace("_", " ").replace(
            "offtarget", "other amplicon")
    return truth


def sample_counts(sid: str, f: dict) -> tuple[list, list]:
    ends, classes = [], []
    for end, table in f["origin"].items():
        for said, row in table.items():
            for truth, n in row.items():
                ends.append({"sample_id": sid, "end": ENDS[end],
                             "flucut": END_CALLS[said], "mapping": truth,
                             "ends": n})
    for said, row in f["category"].items():
        for truth, n in row.items():
            classes.append({"sample_id": sid, "flucut_category": said,
                            "mapping_category": truth,
                            "flucut_origin": FLUCUT_ORIGIN[said],
                            "mapping_origin": mapping_outcome(truth),
                            "amplicons": n})
    return ends, classes


def pooled(table: pd.DataFrame, rows: str, columns: str, values: str,
           row_order: list[str], column_order: list[str]) -> pd.DataFrame:
    """A table of counts summed over the samples, the known classes
    first."""
    wide = table.pivot_table(index=rows, columns=columns, values=values,
                             aggfunc="sum", fill_value=0)
    first = [c for c in column_order if c in wide.columns]
    wide = wide[first + sorted(c for c in wide.columns if c not in first)]
    wide = wide.reindex([r for r in row_order if r in wide.index] +
                        sorted(r for r in wide.index if r not in row_order))
    wide["all"] = wide.sum(axis=1)
    return wide.reset_index()


def main(out: str) -> None:
    ends, classes = [], []
    for row, s in load_summaries():
        e, c = sample_counts(row["sample_id"], s["flucut"])
        ends += e
        classes += c
    ends, classes = pd.DataFrame(ends), pd.DataFrame(classes)
    ends.to_csv(f"{out}/end_origin_counts.tsv", sep="\t", index=False)
    classes.to_csv(f"{out}/read_class_counts.tsv", sep="\t", index=False)
    calls = ["terminal", "internal", "not located", "no primer"]
    frames = []
    for end in ENDS.values():
        wide = pooled(ends[ends.end == end], "flucut", "mapping", "ends",
                      calls, calls)
        wide.insert(0, "end", end)
        frames.append(wide)
    pd.concat(frames).fillna(0).to_csv(f"{out}/end_origin_pooled.tsv",
                                       sep="\t", index=False,
                                       float_format="%.0f")
    pooled(classes, "flucut_category", "mapping_category", "amplicons",
           list(FLUCUT_ORIGIN), list(MEASURED_ORIGIN)).to_csv(
        f"{out}/read_class_pooled.tsv", sep="\t", index=False)
    pooled(classes, "flucut_origin", "mapping_origin", "amplicons",
           ORIGINS, ORIGINS).to_csv(f"{out}/read_origin_pooled.tsv", sep="\t",
                           index=False)
    print(f"count tables written to {out}")


if __name__ == "__main__":
    if len(sys.argv) != 2:
        sys.exit(__doc__)
    main(sys.argv[1])
