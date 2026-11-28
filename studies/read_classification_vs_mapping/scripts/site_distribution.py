#!/usr/bin/env python3
"""
The whole distribution of agreement over the internal priming sites,
and the sites flucut misses.

1. The measure of site_agreement.tsv (reads at a site by each method,
   for the 200 largest sites of each sample: within 20%, below half,
   below a tenth, above double), with the windows harmonised: the sites
   are split by their distance from the terminus, and a site within 60
   template bases of it is internal for the mapping only.
2. Read by read, for every site of every sample: of the ends the
   mapping calls internal there, how many flucut calls internal at the
   same place (its probe within 20 template bases), internal elsewhere,
   terminal, not located, or without a primer. Positions of one sample
   at most 5 bases apart are one site.
3. The sites merged over the samples (same reference, end and site,
   positions at most 5 apart), with what flucut did with their ends;
   the missed ones are those of its lowest recall.

Usage:
    site_distribution.py <results_dir>

Writes, in sites/: harmonised_window.tsv (1), listed_sites.tsv (the
sites of internal_sites.tsv with their distance from the terminus),
sites_read_by_read.tsv
(2), distribution.tsv (the sites of 2 with 50 ends or more, by share
found and distance class) and recurrent_read_by_read.tsv (3).
"""

import os
import sys

import numpy as np
import pandas as pd

from end_call_tables import load_sites, sample_ids
from summaries import ENDS, load_summaries, read_table

MIN_READS = 50
NEAR = 60          # the harmonised window
SAME_PLACE = 20    # flucut's probe this close: the same site
MERGE = 5
# the share of a site's ends found by flucut
SHARE_BINS = [0, 0.1, 0.5, 0.8, np.inf]
SHARE_LABELS = ["below 10%", "10% to 50%", "50% to 80%", "80% or more"]


def reference_table(results: str) -> tuple[dict, dict]:
    """Per sample, the mapping references: name -> (length, t12, t13);
    and flucut's references: name -> (segment, t12)."""
    mapping = {}
    for row, s in load_summaries():
        mapping[row["sample_id"]] = {
            r["name"]: (r["length"], r["terminus_12_bases"],
                        r["terminus_13_bases"]) for r in s["references"]}
    flucut = read_table(f"{results}/window_sweep/flucut_references.tsv")
    return mapping, {r.reference: (r.segment, r.terminus_12_bases)
                     for r in flucut.itertuples()}


def distance(refs: dict, sid: str, ref: str, end: str, pos: int) -> int:
    length, t12, t13 = refs[sid][ref]
    return pos - 1 - t12 if end == "5'" else length - 1 - t13 - (pos - 1)


def harmonised(results: str, refs: dict) -> tuple[pd.DataFrame,
                                                  pd.DataFrame]:
    """The measure of site_agreement.tsv by distance class; and the
    listed sites with their distance from the terminus."""
    sites = read_table(f"{results}/internal_sites.tsv")
    sites["distance"] = [distance(refs, s, r, e, p) for s, r, e, p in zip(
        sites.sample_id, sites.reference, sites.end, sites.position)]
    sites["place"] = np.where(sites.distance <= NEAR,
                              f"within {NEAR} bases of the terminus",
                              f"beyond {NEAR} bases")
    big = sites[sites.reads_mapping >= MIN_READS].copy()
    big["ratio"] = big.reads_flucut / big.reads_mapping
    rows = []
    for place, part in [("all sites", big)] + list(big.groupby("place")):
        r = part.ratio
        rows.append({"sites": place, "sites_from_50_reads": len(part),
                     "within_20_percent": int((np.abs(r - 1) <= 0.2).sum()),
                     "below_half": int((r < 0.5).sum()),
                     "below_tenth": int((r < 0.1).sum()),
                     "above_double": int((r > 2).sum()),
                     "reads_mapping": int(part.reads_mapping.sum()),
                     "reads_flucut": int(part.reads_flucut.sum())})
    table = pd.DataFrame(rows)
    for c in ("within_20_percent", "below_half", "below_tenth",
              "above_double"):
        table[c + "_share"] = (table[c] / table.sites_from_50_reads).round(4)
    return table, sites


def cluster(positions: pd.Series) -> np.ndarray:
    """Cluster numbers of sorted positions, a new one after a gap of more
    than MERGE."""
    gaps = positions.diff().fillna(0) > MERGE
    return gaps.cumsum().to_numpy()


def flucut_outcome(t: pd.DataFrame, refs: dict, frefs: dict, sid: str,
                   gene: pd.Series) -> pd.Series:
    """What flucut called each end the mapping calls internal."""
    out = t.flucut.copy()
    internal = t.flucut == "internal"
    m_t12 = np.array([refs[sid][r][1] for r in t.mapping_reference])
    f_seg = t.flucut_reference.map(lambda r: frefs.get(r, ("", 0))[0])
    f_t12 = t.flucut_reference.map(lambda r: frefs.get(r, ("", 0))[1])
    shift = (t.flucut_position - f_t12) - (t.mapping_position - m_t12)
    same = internal & (f_seg == gene) & (shift.abs() <= SAME_PLACE)
    out[internal] = "internal elsewhere"
    out[same] = "internal, same place"
    return out


def read_by_read(results: str, refs: dict, frefs: dict) -> pd.DataFrame:
    frames = []
    for sid in sample_ids():
        t = load_sites(results, sid)
        t = t[t.mapping == "internal"].copy()
        t["outcome"] = flucut_outcome(t, refs, frefs, sid, t.segment)
        t = t.groupby(["end", "segment", "mapping_reference",
                       "mapping_position", "mapping_distance", "outcome"],
                      as_index=False).ends.sum()
        wide = t.pivot_table(index=["end", "segment", "mapping_reference",
                                    "mapping_position", "mapping_distance"],
                             columns="outcome", values="ends",
                             aggfunc="sum", fill_value=0).reset_index()
        wide = wide.sort_values(["end", "mapping_reference",
                                 "mapping_position"])
        wide["site"] = wide.groupby(["end", "mapping_reference"])[
            "mapping_position"].transform(cluster)
        wide.insert(0, "sample_id", sid)
        frames.append(wide)
    table = pd.concat(frames, ignore_index=True).fillna(0)
    outcomes = ["internal, same place", "internal elsewhere", "terminal",
                "not located", "no primer"]
    for c in outcomes:
        if c not in table:
            table[c] = 0
    keys = ["sample_id", "end", "segment", "mapping_reference", "site"]
    agg = {c: "sum" for c in outcomes}
    agg.update(mapping_position="min", mapping_distance="min")
    sites = table.groupby(keys, as_index=False, sort=False).agg(agg)
    sites["ends_mapping"] = sites[outcomes].sum(axis=1).astype(int)
    for c in outcomes:
        sites[c] = sites[c].astype(int)
    sites["found_share"] = (sites["internal, same place"]
                            / sites.ends_mapping).round(4)
    sites["mapping_distance"] = sites.mapping_distance.astype(int)
    return sites.drop(columns="site")[
        ["sample_id", "end", "segment", "mapping_reference",
         "mapping_position", "mapping_distance", "ends_mapping"]
        + outcomes + ["found_share"]]


def distribution(sites: pd.DataFrame) -> pd.DataFrame:
    big = sites[sites.ends_mapping >= MIN_READS].copy()
    big["place"] = np.where(big.mapping_distance <= NEAR,
                            f"within {NEAR} bases of the terminus",
                            f"beyond {NEAR} bases")
    big["share_found"] = pd.cut(big.found_share, SHARE_BINS,
                                labels=SHARE_LABELS, right=False)
    table = big.groupby(["end", "place", "share_found"], observed=False,
                        as_index=False).agg(sites=("ends_mapping", "size"),
                                            ends_mapping=("ends_mapping",
                                                          "sum"))
    return table


def recurrent(sites: pd.DataFrame) -> pd.DataFrame:
    """Sites merged over the samples (same reference and end, positions
    at most MERGE apart)."""
    outcomes = ["internal, same place", "internal elsewhere", "terminal",
                "not located", "no primer"]
    s = sites.sort_values(["end", "mapping_reference", "mapping_position"])
    s = s.assign(site=s.groupby(["end", "mapping_reference"])[
        "mapping_position"].transform(cluster))
    merged = s.groupby(["end", "mapping_reference", "site"],
                       as_index=False).agg(
        segment=("segment", "first"),
        position=("mapping_position",
                  lambda p: int(np.average(p, weights=s.loc[p.index,
                                                           "ends_mapping"]))),
        mapping_distance=("mapping_distance", "min"),
        samples=("sample_id", "nunique"),
        **{c: (c, "sum") for c in ["ends_mapping"] + outcomes})
    merged["found_share"] = (merged["internal, same place"]
                             / merged.ends_mapping).round(4)
    merged = merged.drop(columns="site").sort_values(
        "ends_mapping", ascending=False)
    return merged[merged.ends_mapping >= MIN_READS]


def main(results: str) -> None:
    out = f"{results}/sites"
    os.makedirs(out, exist_ok=True)
    refs, frefs = reference_table(results)
    table, listed = harmonised(results, refs)
    table.to_csv(f"{out}/harmonised_window.tsv", sep="\t", index=False)
    listed.to_csv(f"{out}/listed_sites.tsv", sep="\t", index=False)
    sites = read_by_read(results, refs, frefs)
    sites.to_csv(f"{out}/sites_read_by_read.tsv", sep="\t", index=False)
    distribution(sites).to_csv(f"{out}/distribution.tsv", sep="\t",
                               index=False)
    recurrent(sites).to_csv(f"{out}/recurrent_read_by_read.tsv", sep="\t",
                            index=False)
    print(f"site tables written to {out}")


if __name__ == "__main__":
    if len(sys.argv) != 2:
        sys.exit(__doc__)
    main(sys.argv[1])
