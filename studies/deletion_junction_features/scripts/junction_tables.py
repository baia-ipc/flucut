#!/usr/bin/env python3
"""The junction table, the recurrence of junctions between samples, and
the libraries that share junctions.

Reads the per-sample junctions of build_junctions.py and writes into
--out:

  junctions.tsv.gz             one row per junction with at least
                               --table-min-reads reads (see README.md)
  library_pairs.tsv            for each pair of samples, the junctions and
                               reads they share, with the type of the pair
  library_pair_summary.tsv     the same by type of pair

and into --work, for feature_summary.py: junction_table.tsv.gz (every
junction, with the columns of junctions.tsv.gz) and
recurrence_null.tsv.gz (the recurrence counts of the null draws).

Coordinate frame. The breakpoints of each sample are positions of the
record the post-hoc tool chose for that segment. To compare samples they
are put on one record per segment, the one chosen most often, by a global
alignment of the two records; a record which aligns with less than 80%
identity (another subtype) keeps its own frame.

Recurrence. A junction with at least --recurrence-min-reads reads recurs in
another sample if that sample has a junction (also with that many reads)
whose two breakpoints are both within the tolerance. Counted: other
samples, other runs, other samples of the same run, other libraries of
the same isolate (samples sharing an isolate), and other isolates in
other runs (independent libraries). Null: per segment, the left and the
right breakpoints of all counted junctions are pooled and paired at
random (each sample keeps its number of junctions), --null-draws times,
with --seed.

A junction is primer-proximal if a breakpoint lies within
--proximal-distance bases of an internal priming site of its sample or of
a terminal primer.
"""
import argparse
import os

import numpy as np
import pandas as pd

from junction_files import (GZIP, NO_SITE, isolate_sets, load,
                            nearest, read_samples, same_isolate)
from deletion_reads.junctions import matched_samples, random_junctions
from junction_sequences import position_map
from studylib.sequences import fasta_by_name

MIN_DELETION = 100


def frames(j: pd.DataFrame, references: dict[str, str]) -> pd.DataFrame:
  """Breakpoints on one record per segment: columns frame, frame_left,
  frame_right."""
  use = j.groupby(["gene", "reference"])["sample_id"].nunique() \
      .reset_index(name="samples")
  canon = use.sort_values(["gene", "samples", "reference"],
                          ascending=[True, False, True]) \
      .groupby("gene").head(1).set_index("gene")["reference"].to_dict()
  j = j.copy()
  j["frame"] = j["reference"]
  j["frame_left"] = j["left_breakpoint"]
  j["frame_right"] = j["right_breakpoint"]
  for (gene, ref), _ in use.groupby(["gene", "reference"]):
    target = canon[gene]
    if ref == target:
      continue
    m, ident = position_map(references[ref], references[target])
    if ident < 0.8:
      print(f"{ref} ({gene}) keeps its own frame: identity {ident:.3f} "
            f"with {target}")
      continue
    sel = j["reference"] == ref
    n = len(m) - 1
    j.loc[sel, "frame"] = target
    j.loc[sel, "frame_left"] = m[j.loc[sel, "left_breakpoint"]
                                 .clip(1, n).to_numpy()]
    j.loc[sel, "frame_right"] = m[j.loc[sel, "right_breakpoint"]
                                  .clip(1, n).to_numpy()]
  for gene, ref in sorted(canon.items()):
    print(f"frame of {gene}: {ref}")
  return j


def recurrence(j: pd.DataFrame, samples: pd.DataFrame, tolerance: int
               ) -> list[np.ndarray]:
  """Matched samples (indices into `samples`) of each row of `j`, frame
  by frame."""
  idx = {s: i for i, s in enumerate(samples["sample_id"])}
  out: list[np.ndarray] = [np.empty(0, dtype=np.int64)] * len(j)
  S_all = j["sample_id"].map(idx).to_numpy()
  for frame, rows in j.groupby("frame").indices.items():
    res = matched_samples(j["frame_left"].to_numpy()[rows],
                          j["frame_right"].to_numpy()[rows],
                          S_all[rows], tolerance)
    for r, m in zip(rows, res):
      out[r] = m
  return out


def recurrence_counts(own: np.ndarray, matched: list[np.ndarray],
                      samples: pd.DataFrame) -> pd.DataFrame:
  """Counts of the matched samples of each junction by kind."""
  run = samples["run"].to_numpy()
  isos = isolate_sets(samples)
  rows = []
  for o, m in zip(own, matched):
    same_run = run[m] == run[o]
    same_iso = np.array([same_isolate(isos[k], isos[o]) for k in m],
                        dtype=bool)
    rows.append((len(m), len(set(run[m]) - {run[o]}), int(same_run.sum()),
                 int(same_iso.sum()),
                 int((~same_run & ~same_iso).sum())))
  return pd.DataFrame(rows, columns=[
      "recurrence_samples", "recurrence_runs", "recurrence_same_run",
      "recurrence_same_isolate", "recurrence_independent"])


def pair_type(a: dict, b: dict) -> str:
  if same_isolate(a["isolates"], b["isolates"]):
    return "same isolate"
  if a["run"] == b["run"]:
    return "other isolate, same run"
  return "other isolate, other run"


def library_pairs(elig: pd.DataFrame, matched: list[np.ndarray],
                  samples: pd.DataFrame) -> pd.DataFrame:
  """For each ordered pair of samples (a, b): junctions of a found in b
  and the reads of a in them; then made symmetric by averaging the two
  directions."""
  n = len(samples)
  idx = {s: i for i, s in enumerate(samples["sample_id"])}
  own = elig["sample_id"].map(idx).to_numpy()
  reads = elig["reads"].to_numpy()
  jn = np.zeros((n, n))
  rd = np.zeros((n, n))
  for o, m, r in zip(own, matched, reads):
    jn[o, m] += 1
    rd[o, m] += r
  tot_j = np.bincount(own, minlength=n).astype(float)
  tot_r = np.bincount(own, weights=reads, minlength=n)
  recs = samples.to_dict("records")
  for r, isos in zip(recs, isolate_sets(samples)):
    r["isolates"] = isos
  rows = []
  for a in range(n):
    for b in range(a + 1, n):
      if tot_j[a] == 0 or tot_j[b] == 0:
        continue
      rows.append({
          "sample_a": recs[a]["sample_id"], "sample_b": recs[b]["sample_id"],
          "type": pair_type(recs[a], recs[b]),
          "junctions_a": int(tot_j[a]), "junctions_b": int(tot_j[b]),
          "shared_junction_share": round(
              (jn[a, b] / tot_j[a] + jn[b, a] / tot_j[b]) / 2, 4),
          "shared_read_share": round(
              (rd[a, b] / tot_r[a] + rd[b, a] / tot_r[b]) / 2, 4)})
  df = pd.DataFrame(rows)
  if len(df):
    # each pair against the pairs of other isolates with the same run
    # relation: share of those with a smaller shared read share
    same_run = np.array([samples.loc[samples["sample_id"] == x, "run"]
                         .iloc[0] for x in df["sample_a"]]) == \
        np.array([samples.loc[samples["sample_id"] == x, "run"].iloc[0]
                  for x in df["sample_b"]])
    df["same_run"] = same_run
    base = {True: np.sort(df.loc[same_run & (df["type"] != "same isolate"),
                                 "shared_read_share"].to_numpy()),
            False: np.sort(df.loc[~same_run & (df["type"] != "same isolate"),
                                  "shared_read_share"].to_numpy())}
    df["percentile_among_other_isolates"] = [
        round(float(np.searchsorted(base[sr], v) / max(base[sr].size, 1)),
              4) for sr, v in zip(df["same_run"], df["shared_read_share"])]
  return df


def main() -> None:
  p = argparse.ArgumentParser(description=__doc__,
                              formatter_class=argparse.RawTextHelpFormatter)
  p.add_argument("--samples", required=True)
  p.add_argument("--junctions", required=True,
                 help="the directory of junctions/<sample>.tsv.gz")
  p.add_argument("--recurrence-tolerance", type=int, default=2)
  p.add_argument("--recurrence-tolerances", default="0,2,5,10")
  p.add_argument("--recurrence-min-reads", type=int, default=3)
  p.add_argument("--table-min-reads", type=int, default=2)
  p.add_argument("--proximal-distance", type=int, default=20)
  p.add_argument("--null-draws", type=int, default=10)
  p.add_argument("--seed", type=int, required=True)
  p.add_argument("--work", required=True)
  p.add_argument("--out", required=True)
  a = p.parse_args()

  samples = read_samples(a.samples)
  refs = {}
  for path in sorted(set(samples["references"])):
    refs.update(fasta_by_name(path))
  j = load(a.junctions, "junctions", samples)
  j = j.merge(samples[["sample_id", "run", "barcode", "isolate"]],
              on="sample_id")
  j = frames(j, refs)

  # primer proximity
  j["site_distance"] = nearest(j, "left_site_distance",
                               "right_site_distance")
  j["recurrent_site_distance"] = nearest(j, "left_recurrent_site_distance",
                                         "right_recurrent_site_distance")
  j["terminus_distance"] = np.minimum(j["left_terminus_distance"],
                                      j["right_terminus_distance"])
  j["nearest_primer_distance"] = np.minimum(j["site_distance"],
                                            j["terminus_distance"])
  near_site = j["site_distance"] <= a.proximal_distance
  near_term = j["terminus_distance"] <= a.proximal_distance
  j["primer_proximal"] = near_site | near_term
  j["proximal_to"] = np.select(
      [near_site & near_term, near_site, near_term],
      ["internal site and terminal primer", "internal site",
       "terminal primer"], "")

  # recurrence
  tols = sorted({int(t) for t in a.recurrence_tolerances.split(",")}
                | {a.recurrence_tolerance})
  elig_mask = j["reads"] >= a.recurrence_min_reads
  elig = j[elig_mask].reset_index()
  idx = {s: i for i, s in enumerate(samples["sample_id"])}
  own = elig["sample_id"].map(idx).to_numpy()
  rec_cols = {}
  matched_main = None
  for t in tols:
    m = recurrence(elig, samples, t)
    counts = recurrence_counts(own, m, samples)
    if t == a.recurrence_tolerance:
      matched_main = m
      for c in counts.columns:
        rec_cols[c] = counts[c].to_numpy()
    else:
      rec_cols[f"recurrence_runs_t{t}"] = counts["recurrence_runs"] \
          .to_numpy()
  for c, v in rec_cols.items():
    j[c] = -1
    j.loc[elig["index"].to_numpy(), c] = v

  # null of recurrence: breakpoints paired at random within each frame
  rng = np.random.default_rng([a.seed, 1])
  null_rows = []
  for draw in range(a.null_draws):
    parts = []
    for frame, g in elig.groupby("frame"):
      Lp, Rp = g["frame_left"].to_numpy(), g["frame_right"].to_numpy()
      for s, gs in g.groupby("sample_id"):
        rl, rr = random_junctions(Lp, Rp, len(gs), MIN_DELETION, rng)
        parts.append(pd.DataFrame({"sample_id": s, "frame": frame,
                                   "frame_left": rl,
                                   "frame_right": rr}))
    rnd = pd.concat(parts, ignore_index=True)
    m = recurrence(rnd, samples, a.recurrence_tolerance)
    counts = recurrence_counts(rnd["sample_id"].map(idx).to_numpy(), m,
                               samples)
    counts["draw"] = draw
    null_rows.append(counts)
  rec_null = pd.concat(null_rows, ignore_index=True)

  # library pairs
  pairs = library_pairs(elig, matched_main, samples)
  pairs.to_csv(os.path.join(a.out, "library_pairs.tsv"), sep="\t",
               index=False)
  ps = pairs.groupby("type").agg(
      pairs=("type", "size"),
      median_shared_junction_share=("shared_junction_share", "median"),
      median_shared_read_share=("shared_read_share", "median"),
      mean_shared_junction_share=("shared_junction_share", "mean"),
      mean_shared_read_share=("shared_read_share", "mean")).round(4) \
      .reset_index()
  ps.to_csv(os.path.join(a.out, "library_pair_summary.tsv"), sep="\t",
            index=False)

  # junction table
  table = j[j["reads"] >= a.table_min_reads]
  cols = ["sample_id", "run", "barcode", "isolate", "gene", "reference",
          "start", "end", "left_breakpoint", "right_breakpoint",
          "deletion_length", "reads", "intervals", "microhomology",
          "left_site_distance", "right_site_distance", "site_distance",
          "recurrent_site_distance", "left_terminus_distance",
          "right_terminus_distance", "terminus_distance",
          "nearest_primer_distance", "primer_proximal", "proximal_to",
          "frame", "frame_left", "frame_right"] + list(rec_cols)
  out = table[cols].sort_values(["sample_id", "gene", "start", "end"])
  for c in ("site_distance", "recurrent_site_distance",
            "nearest_primer_distance"):
    out[c] = out[c].where(out[c] < NO_SITE, -1)
  out.to_csv(os.path.join(a.out, "junctions.tsv.gz"), sep="\t", index=False,
             compression=GZIP)

  # every junction, and the null of recurrence, for feature_summary.py
  j[["junction"] + cols].to_csv(
      os.path.join(a.work, "junction_table.tsv.gz"), sep="\t", index=False,
      compression=GZIP)
  rec_null.to_csv(os.path.join(a.work, "recurrence_null.tsv.gz"), sep="\t",
                  index=False, compression=GZIP)


if __name__ == "__main__":
  main()
