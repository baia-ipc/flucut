#!/usr/bin/env python3
"""
What IRMA did with each kind of read, as the mapping classifies the
reads: for the IRMA run on the raw reads and the one on the reads
written by flucut, the reads of each kind that IRMA assembled.

Usage:
    irma_table.py <out_per_sample.tsv> <out_pooled.tsv>
"""

import sys

import pandas as pd

from summaries import load_summaries

RUNS = {"IRMA": "raw reads", "flucut_IRMA": "reads written by flucut"}


def main(out: str, out_pooled: str) -> None:
    rows = []
    for row, s in load_summaries():
        for run in s["irma"]:
            for kind, counts in run["reads_by_kind"].items():
                rows.append({"sample_id": row["sample_id"],
                             "irma_input": RUNS.get(run["label"],
                                                    run["label"]),
                             "read_kind": kind,
                             "assembled": counts.get("True", 0),
                             "not_assembled": counts.get("False", 0)})
    table = pd.DataFrame(rows)
    table.to_csv(out, sep="\t", index=False)
    pooled = table.groupby(["read_kind", "irma_input"], as_index=False)[
        ["assembled", "not_assembled"]].sum()
    pooled["reads"] = pooled.assembled + pooled.not_assembled
    pooled["share_assembled"] = pooled.assembled / pooled.reads
    pooled.to_csv(out_pooled, sep="\t", index=False, float_format="%.5g")
    print(f"IRMA tables written to {out} and {out_pooled}")


if __name__ == "__main__":
    if len(sys.argv) != 3:
        sys.exit(__doc__)
    main(sys.argv[1], sys.argv[2])
