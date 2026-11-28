#!/usr/bin/env python3
"""
Internal priming sites: the sites the mapping finds in each sample with
the reads flucut reports at the same place, the sites only flucut
reports, and the sites that recur across samples.

Usage:
    priming_site_tables.py <results_dir>

Writes internal_sites.tsv (the 200 largest sites of each sample),
sites_only_flucut.tsv, recurrent_sites.tsv and site_agreement.tsv (one
row per sample).
"""

import sys

import numpy as np
import pandas as pd

from summaries import ENDS, load_summaries, ratio

MERGE_DISTANCE = 5     # sites of two samples this close are one site
MIN_READS = 50         # a site large enough to judge
RANK = 4               # "among the largest sites of a sample"


def sample_sites(sid: str, s: dict) -> tuple[list, list]:
    genes = {r["name"]: r["gene"] for r in s["references"]}
    found = [{"sample_id": sid, "gene": site["gene"],
              "reference": site["reference"], "end": ENDS[site["side"]],
              "position": site["position"], "from": site["from"],
              "to": site["to"],
              "primer_template_mismatches": site["mismatches"],
              "rank_in_sample": rank,
              "reads_mapping": site["reads"],
              "reads_flucut": site["flucut_reads"]}
             for rank, site in enumerate(s["internal_sites"], 1)]
    only = [{"sample_id": sid, "gene": genes.get(site["reference"], ""),
             "reference": site["reference"], "end": ENDS[site["end"]],
             "position": site["position"], "reads_flucut": site["reads"]}
            for site in s["flucut"]["sites_only_flucut"]]
    return found, only


def add_clusters(sites: pd.DataFrame) -> pd.DataFrame:
    """Give the sites of all samples a common name: positions on the same
    reference and end at most MERGE_DISTANCE apart are one site, named by
    the position with the most reads."""
    sites = sites.sort_values(["gene", "reference", "end", "position"])
    same = (sites[["gene", "reference", "end"]].shift()
            == sites[["gene", "reference", "end"]]).all(axis=1)
    near = sites.position.diff().le(MERGE_DISTANCE)
    sites["cluster"] = (~(same & near)).cumsum()
    top = sites.loc[sites.groupby("cluster").reads_mapping.idxmax(),
                    ["cluster", "position"]]
    names = dict(zip(top.cluster, top.position))
    sites["site_position"] = sites.cluster.map(names)
    return sites.drop(columns="cluster")


def recurrent(sites: pd.DataFrame, n_samples: int) -> pd.DataFrame:
    keys = ["gene", "reference", "end", "site_position"]
    per_sample = sites.groupby(keys + ["sample_id"], as_index=False).agg(
        reads_mapping=("reads_mapping", "sum"),
        reads_flucut=("reads_flucut", "max"),
        rank=("rank_in_sample", "min"))
    per_sample["flucut_over_mapping"] = \
        per_sample.reads_flucut / per_sample.reads_mapping
    table = per_sample.groupby(keys).agg(
        samples=("sample_id", "nunique"),
        samples_among_largest=("rank", lambda r: int((r <= RANK).sum())),
        reads_mapping=("reads_mapping", "sum"),
        reads_flucut=("reads_flucut", "sum"),
        median_ratio=("flucut_over_mapping", "median"),
        lowest_ratio=("flucut_over_mapping", "min"),
        highest_ratio=("flucut_over_mapping", "max")).reset_index()
    table["flucut_over_mapping"] = table.reads_flucut / table.reads_mapping
    table["share_of_samples"] = table.samples / n_samples
    return table.sort_values("reads_mapping", ascending=False)


def agreement(sid: str, s: dict, found: list, only: list) -> dict:
    """How the sites of one sample compare."""
    big = [x for x in found if x["reads_mapping"] >= MIN_READS]
    ratios = np.array([x["reads_flucut"] / x["reads_mapping"] for x in big])
    counts = np.array([[x["reads_mapping"], x["reads_flucut"]]
                       for x in found], dtype=float).reshape(-1, 2)
    r = None
    if len(counts) > 2 and counts.std(axis=0).min() > 0:
        r = float(np.corrcoef(np.log10(counts[:, 0] + 1),
                              np.log10(counts[:, 1] + 1))[0, 1])
    return {
        "sample_id": sid, "sites_mapping": s["internal_sites_total"],
        "sites_listed": len(found),
        "reads_at_listed_sites_mapping": int(counts[:, 0].sum()),
        "reads_at_listed_sites_flucut": int(counts[:, 1].sum()),
        "flucut_over_mapping": ratio(counts[:, 1].sum(),
                                     counts[:, 0].sum()),
        "log_correlation": r,
        f"sites_from_{MIN_READS}_reads": len(big),
        "of_them_flucut_within_20_percent":
            int((np.abs(ratios - 1) <= 0.2).sum()),
        "of_them_flucut_below_half": int((ratios < 0.5).sum()),
        "of_them_flucut_below_tenth": int((ratios < 0.1).sum()),
        "of_them_flucut_above_double": int((ratios > 2).sum()),
        "sites_only_flucut_listed": len(only),
        "reads_at_sites_only_flucut":
            sum(x["reads_flucut"] for x in only),
        f"sites_only_flucut_from_{MIN_READS}_reads":
            sum(x["reads_flucut"] >= MIN_READS for x in only)}


def main(out: str) -> None:
    found, only, per_sample = [], [], []
    for row, s in load_summaries():
        f, o = sample_sites(row["sample_id"], s)
        found += f
        only += o
        per_sample.append(agreement(row["sample_id"], s, f, o))
    sites = add_clusters(pd.DataFrame(found))
    sites.sort_values(["sample_id", "rank_in_sample"]).to_csv(
        f"{out}/internal_sites.tsv", sep="\t", index=False)
    pd.DataFrame(only).to_csv(f"{out}/sites_only_flucut.tsv", sep="\t",
                              index=False)
    recurrent(sites, len(per_sample)).to_csv(
        f"{out}/recurrent_sites.tsv", sep="\t", index=False,
        float_format="%.4g")
    pd.DataFrame(per_sample).to_csv(f"{out}/site_agreement.tsv", sep="\t",
                                    index=False, float_format="%.4g")
    print(f"priming site tables written to {out}")


if __name__ == "__main__":
    if len(sys.argv) != 2:
        sys.exit(__doc__)
    main(sys.argv[1])
