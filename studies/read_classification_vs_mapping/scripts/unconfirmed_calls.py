#!/usr/bin/env python3
"""
The 5' ends flucut calls internal where the mapping finds no primer:
the ends that the strict precision (`internal_5p_confirmed_or_primer_seen`)
counts against flucut, and for which the summaries cannot tell which
method is right.

Each end is described by
- the class the mapping gives its amplicon;
- where the mapping's alignment begins, against the site where flucut
  located the probe (in template bases from the terminus): at the same
  base (2 bases), within 20 bases, further in, before it, or on another
  segment;
- whether flucut's site is a site of the same sample at which the
  mapping itself finds internally primed ends (at least MIN_SITE ends
  within 5 bases): a known site.

Also the opposite calls at the 5' end: the ends flucut calls internal
and the mapping terminal, per sample, by segment, the class of the
mapping's amplicon and where flucut located the probe (in 50-base
bins of its reference).

Usage:
    unconfirmed_calls.py <results_dir>

Writes sites/unconfirmed_calls.tsv (ends by segment, mapping class,
place, known site and the position where flucut located the probe) and sites/opposite_calls.tsv, and prints the
shares.
"""

import sys

import numpy as np
import pandas as pd

from end_call_tables import load_sites, sample_ids
from site_distribution import reference_table

MIN_SITE = 10
NEAR = 5


def template_position(t: pd.DataFrame, refs: dict, frefs: dict, sid: str):
    """Template coordinates of the mapping's end and of flucut's site."""
    m_t12 = np.array([refs[sid][r][1] for r in t.mapping_reference])
    f_t12 = t.flucut_reference.map(lambda r: frefs.get(r, ("", 0))[1])
    f_seg = t.flucut_reference.map(lambda r: frefs.get(r, ("", 0))[0])
    return t.mapping_position - m_t12, t.flucut_position - f_t12, f_seg


def sample_table(results: str, sid: str, refs: dict, frefs: dict):
    t = load_sites(results, sid)
    t = t[t.end == "5'"]
    # the sites of the mapping in this sample, in template coordinates
    primed = t[(t.mapping == "internal")]
    m_pos, _, _ = template_position(primed, refs, frefs, sid)
    site_ends = primed.assign(pos=m_pos).groupby(["segment", "pos"]).ends \
        .sum()
    calls = t[(t.flucut == "internal") & (t.mapping == "no primer")].copy()
    if calls.empty:
        return None
    m_pos, f_pos, f_seg = template_position(calls, refs, frefs, sid)
    shift = m_pos - f_pos
    calls["place"] = np.select(
        [f_seg != calls.segment, shift.abs() <= 2, shift.abs() <= 20,
         shift > 20],
        ["another segment", "same base", "within 20 bases",
         "alignment begins further in"], "alignment begins before the site")
    known = []
    for seg, pos in zip(calls.segment, f_pos):
        if seg in site_ends.index.get_level_values(0):
            near = site_ends.loc[seg]
            near = near[(near.index >= pos - NEAR) & (near.index <= pos + NEAR)]
            known.append(near.sum() >= MIN_SITE)
        else:
            known.append(False)
    calls["known_site"] = np.where(known, "known site", "no site of the "
                                   "mapping there")
    calls["flucut_reference"] = calls.flucut_reference
    calls["flucut_position"] = calls.flucut_position.astype(int)
    return calls.groupby(["segment", "mapping_category", "place",
                          "known_site", "flucut_reference",
                          "flucut_position"], as_index=False).ends.sum()


def opposite_calls(results: str) -> pd.DataFrame:
    frames = []
    for sid in sample_ids():
        t = load_sites(results, sid)
        t = t[(t.end == "5'") & (t.flucut == "internal")
              & (t.mapping == "terminal")]
        t = t.assign(sample_id=sid,
                     flucut_bin=(t.flucut_position // 50 * 50).astype(int))
        frames.append(t.groupby(["sample_id", "segment", "mapping_category",
                                 "flucut_reference", "flucut_bin"],
                                as_index=False).ends.sum())
    return pd.concat(frames, ignore_index=True)


def main(results: str) -> None:
    opposite = opposite_calls(results)
    opposite.to_csv(f"{results}/sites/opposite_calls.tsv", sep="\t",
                    index=False)
    top = opposite.groupby(["segment", "mapping_category", "flucut_bin"]) \
        .agg(ends=("ends", "sum"), samples=("sample_id", "nunique")) \
        .sort_values("ends", ascending=False).head(3)
    print(f"{opposite.ends.sum()} 5' ends internal for flucut, terminal for "
          f"the mapping; largest groups:\n{top.to_string()}")
    refs, frefs = reference_table(results)
    frames = []
    for sid in sample_ids():
        t = sample_table(results, sid, refs, frefs)
        if t is not None:
            frames.append(t)
    table = pd.concat(frames).groupby(
        ["segment", "mapping_category", "place", "known_site",
         "flucut_reference", "flucut_position"], as_index=False).ends.sum()
    table.to_csv(f"{results}/sites/unconfirmed_calls.tsv", sep="\t",
                 index=False)
    n = table.ends.sum()
    print(f"{n} ends flucut calls internal without a primer in the mapping")
    for key in ("mapping_category", "place", "known_site", "segment"):
        shares = (table.groupby(key).ends.sum() / n).sort_values(
            ascending=False)
        print(f"by {key}: " + ", ".join(f"{k} {v:.1%}"
                                        for k, v in shares.items()))


if __name__ == "__main__":
    if len(sys.argv) != 2:
        sys.exit(__doc__)
    main(sys.argv[1])
