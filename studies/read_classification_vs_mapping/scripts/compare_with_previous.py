#!/usr/bin/env python3
"""
The main measures of this run next to those of the run it replaced
(<out>/previous_results/results), and the complete amplicons by segment.

Usage:
    compare_with_previous.py <results> <previous-results>

Writes <results>/comparison_with_previous.tsv (agreement of the origins,
precision, recall and F1 of the end calls, the number of read classes)
and <results>/complete_amplicons_by_segment.tsv (the complete amplicons
the mapping finds in each segment, over all samples, before and now; the
gain is the reads whose two alignments the classifier now joins when
they are one alignment split by the aligner).
"""

import sys

import pandas as pd


def table(results: str, name: str) -> pd.DataFrame:
  return pd.read_csv(f"{results}/{name}", sep="\t", keep_default_na=False)


def measures(results: str) -> dict:
  out = {}
  same = table(results, "precision_recall/same_origin.tsv")
  same = same[(same.stratum == "all samples") & (same.group == "all")]
  for _, r in same.iterrows():
    out[f"agreement of origins, {r.end} ends"] = r.share
  pooled = table(results, "precision_recall/pooled.tsv")
  pooled = pooled[(pooled.stratum == "all samples")
                  & (pooled.group == "all")]
  for _, r in pooled.iterrows():
    for key in ("recall", "fpr", "precision", "f1"):
      out[f"{key}, {r.end} {r['class']}"] = r[key]
  classes = table(results, "read_class_pooled.tsv")
  out["read classes of flucut"] = len(classes)
  return out


def main(results: str, previous: str) -> None:
  now, before = measures(results), measures(previous)
  rows = [{"measure": k, "previous": before.get(k), "now": v}
          for k, v in now.items()]
  pd.DataFrame(rows).to_csv(f"{results}/comparison_with_previous.tsv",
                            sep="\t", index=False, float_format="%.6g")
  cols = ["gene", "complete_amplicons_mapping"]
  total = {}
  for label, path in (("previous", previous), ("now", results)):
    segments = table(path, "segments.tsv")[cols]
    segments = segments.assign(n=pd.to_numeric(
        segments.complete_amplicons_mapping, errors="coerce").fillna(0))
    total[label] = segments.groupby("gene").n.sum()
  by_segment = pd.DataFrame(total).fillna(0).astype(int)
  by_segment["gain"] = by_segment["now"] - by_segment["previous"]
  by_segment.reset_index().to_csv(
      f"{results}/complete_amplicons_by_segment.tsv", sep="\t", index=False)
  print(f"comparison written to {results}")


if __name__ == "__main__":
  if len(sys.argv) != 3:
    sys.exit(__doc__)
  main(*sys.argv[1:])
