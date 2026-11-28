#!/usr/bin/env python3
"""
Summaries of the agreement measures over the samples: pooled counts,
median, range and worst sample of each measure (for all samples and for
each subset the dataset names in its column `subset`), the same by groups
of samples, and the rank correlation of each measure with the properties
of the sample.

Usage:
    summarise.py <results_dir>

Reads sample_measures.tsv and measures.tsv; writes summary_measures.tsv,
summary_by_group.tsv and summary_correlations.tsv.
"""

import sys

import pandas as pd

from summaries import read_table, sample_rows

MIN_CASES = 20     # a share over fewer cases is not judged ...
# ... except the measures counted over the eight segments of a sample
PER_SEGMENT = {"same_segment_state", "same_main_length"}
# measures without counts: one value per sample
VALUES = ["depth_ratio", "depth_difference", "depth_in_other_band",
          "ha_depth_difference", "ha_correlation", "ha_depth_in_other_band",
          "ha_deletion_depth_ratio", "site_reads_flucut_over_mapping",
          "site_log_correlation"]
# measures where a larger value is worse
LOWER_IS_BETTER = {"primer_bases_left", "template_removed",
                   "internal_5p_called_terminal", "internal_5p_not_located",
                   "internal_5p_no_primer", "deletion_called_full",
                   "full_called_deletion", "not_influenza_called_influenza",
                   "full_class_not_influenza", "depth_difference",
                   "depth_in_other_band", "ha_depth_difference",
                   "ha_depth_in_other_band"}
# measures where the distance from 1 is what matters
RATIOS = {"depth_ratio", "ha_deletion_depth_ratio",
          "site_reads_flucut_over_mapping", "complete_amplicons_ratio"}
KEY = ["same_origin", "internal_5p_confirmed", "internal_5p_found",
       "terminal_5p_found", "position_5p_within_20", "same_read_origin",
       "deletion_class_confirmed", "deletion_class_found",
       "primer_bases_left", "depth_difference", "ha_depth_difference",
       "depth_in_other_band", "same_segment_state"]
PROPERTIES = ["reads", "influenza_share", "deletion_share",
              "internal_5p_share", "median_read_quality",
              "error_rate_estimate"]


def subsets() -> dict[str, set[str]]:
    """The samples of each subset named in the dataset (column
    `subset`), by name."""
    out: dict[str, set[str]] = {}
    for row in sample_rows():
        if row.get("subset"):
            out.setdefault(row["subset"], set()).add(row["sample_id"])
    return out


def judged(table: pd.DataFrame, measure: str) -> pd.DataFrame:
    if measure + "_of" in table and measure not in PER_SEGMENT:
        table = table[table[measure + "_of"] >= MIN_CASES]
    return table.dropna(subset=[measure])


def worst_row(rows: pd.DataFrame, measure: str) -> pd.Series:
    values = rows[measure]
    if measure in RATIOS:
        return rows.loc[(values - 1).abs().idxmax()]
    return rows.loc[values.idxmax() if measure in LOWER_IS_BETTER
                    else values.idxmin()]


def describe(table: pd.DataFrame, measure: str) -> dict:
    rows = judged(table, measure)
    out = {"measure": measure, "samples": len(table),
           "samples_judged": len(rows)}
    if measure + "_of" in table:
        n, of = table[measure + "_n"].sum(), table[measure + "_of"].sum()
        out.update(pooled_count=int(n), pooled_of=int(of),
                   pooled=n / of if of else None)
    if rows.empty:
        return out
    values = rows[measure]
    worst = worst_row(rows, measure)
    out.update(median=values.median(), lowest=values.min(),
               highest=values.max(), first_quartile=values.quantile(0.25),
               third_quartile=values.quantile(0.75),
               worst_sample=worst["sample"], worst_value=worst[measure])
    return out


def groups(table: pd.DataFrame) -> dict[str, pd.Series]:
    thirds = lambda column: pd.qcut(table[column], 3, duplicates="drop"
                                    ).astype(str)
    out = {
        "chemistry": table.chemistry,
        "subtype (flucut)": table.subtype_flucut,
        "role": table.role,
        "reads (thirds)": thirds("reads"),
        "share of reads that map to influenza": pd.cut(
            table.influenza_share, [0, 0.5, 0.95, 1.0001], right=False,
            labels=["under 50%", "50% to under 95%", "95% or more"]
        ).astype(str),
        "share of amplicons with a deletion (thirds)":
            thirds("deletion_share"),
        "median read quality (thirds)": thirds("median_read_quality")}
    # a label the dataset does not give is not a grouping
    return {name: labels for name, labels in out.items()
            if labels.notna().any() and (labels.astype(str) != "").any()}


def by_group(table: pd.DataFrame) -> pd.DataFrame:
    rows = []
    for name, labels in groups(table).items():
        for label, part in table.groupby(labels):
            for measure in KEY:
                entry = describe(part, measure)
                entry = {"grouping": name, "group": label, **entry}
                rows.append(entry)
    return pd.DataFrame(rows)


def correlations(table: pd.DataFrame, measures: list[str]) -> pd.DataFrame:
    rows = []
    for measure in measures:
        part = judged(table, measure)
        entry = {"measure": measure, "samples": len(part)}
        for prop in PROPERTIES:
            entry[prop] = part[measure].rank().corr(part[prop].rank())
        rows.append(entry)
    return pd.DataFrame(rows)


def write(table: pd.DataFrame, path: str) -> None:
    """Counts as whole numbers, shares with six digits."""
    for column in ("pooled_count", "pooled_of"):
        table[column] = table[column].astype("Int64")
    table.to_csv(path, sep="\t", index=False, float_format="%.6g")


def main(out: str) -> None:
    table = read_table(f"{out}/sample_measures.tsv")
    listed = read_table(f"{out}/measures.tsv")
    # the measures whose values are in sample_measures.tsv (those of
    # the end calls are summarised by precision_recall.py)
    listed = listed[listed["values"] == "sample_measures.tsv"]
    measures = list(listed.measure) + VALUES
    sets = [("all samples", table)] + [
        (name, table[table.sample_id.isin(ids)])
        for name, ids in sorted(subsets().items())]
    rows = [{"set": label, **describe(part, measure)}
            for label, part in sets for measure in measures]
    write(pd.DataFrame(rows), f"{out}/summary_measures.tsv")
    write(by_group(table), f"{out}/summary_by_group.tsv")
    correlations(table, measures).to_csv(
        f"{out}/summary_correlations.tsv", sep="\t", index=False,
        float_format="%.3f")
    print(f"summaries of {len(table)} samples written to {out}")


if __name__ == "__main__":
    if len(sys.argv) != 2:
        sys.exit(__doc__)
    main(sys.argv[1])
