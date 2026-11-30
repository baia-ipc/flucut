#!/usr/bin/env python3
"""
The detection by DIPScan and by flucut, by simulated share of deletion
reads, in two subsets of the same genomes with different numbers of
reads, as a LaTeX table: all genomes whose deletion is given on the
reference, then the influenza A and the influenza B genomes alone.

Usage:
  latex_table.py [options] <subsets> <low> <high>

Arguments:
  <subsets>  The folder of the subset tables (results/subsets).
  <low>      The subset with fewer read pairs per sample.
  <high>     The subset with more read pairs per sample.

Options:
  --data <text>    What the subsets are, for the caption.
  --truth <text>   Where the simulated deletions come from, for the
                   caption.
  -h --help        Show this help message and exit.

Reads <subsets>/<subset>/by_share{,_A,_B}.tsv and all_samples.tsv;
writes the table to the standard output. The read pairs, the number of
genomes and mixtures and the range of the deletion lengths are taken
from the tables.
"""

import os

import pandas as pd
from docopt import docopt

from studylib.tables import read_frame

PARTS = [("by_share.tsv", "all genomes"),
         ("by_share_A.tsv", "influenza A genomes"),
         ("by_share_B.tsv", "influenza B genomes")]
# the two rows of the column heads of each subset
HEAD = "DIPScan & flucut & median junction"
UNDER = r"selects & $\geq$10 reads & reads (DS/fc)"
WORDS = ["zero", "one", "two", "three", "four", "five", "six", "seven",
         "eight", "nine", "ten", "eleven", "twelve", "thirteen",
         "fourteen", "fifteen", "sixteen", "seventeen", "eighteen",
         "nineteen", "twenty"]


def word(n: int) -> str:
  return WORDS[n] if n < len(WORDS) else f"{n:,}"


def cells(row: pd.Series) -> str:
  n = int(row["samples"])
  return "%d/%d & %d/%d & %d/%d" % (
    int(row["dipscan_detected"]), n, int(row["flucut_10_or_more_reads"]),
    n, round(row["dipscan_junction_reads_median"]),
    round(row["flucut_reads_at_junction_median"]))


def facts(subsets: str, low: str, high: str) -> dict:
  """read pairs per sample of each subset, genomes, mixtures and the
  range of the deletion lengths (deletions on the reference)"""
  tables = {s: read_frame(os.path.join(subsets, s, "all_samples.tsv"),
                          dtype={"genome": str})
            for s in (low, high)}
  known = tables[low][tables[low]["in_truth_table"] == "yes"]
  return {"pairs": [int(tables[s]["read_pairs"].median())
                    for s in (low, high)],
          "genomes": known["genome"].nunique(),
          "mixtures": known["delvg_read_share"].nunique(),
          "shortest": int(known["deletion_length"].min()),
          "longest": int(known["deletion_length"].max())}


def caption(f: dict, data: str, truth: str) -> str:
  low, high = f["pairs"]
  return (
    f"flucut and DIPScan on {data}, at {low:,} and at {high:,} read pairs "
    f"per sample: the {word(f['genomes'])} genomes of {truth}, each mixed "
    f"with its deletion-carrying counterpart in {word(f['mixtures'])} "
    f"proportions (deletions of {f['shortest']:,} to {f['longest']:,} "
    f"bases), together and by type of influenza. flucut makes no "
    f"per-sample call: the threshold of ten reads carrying the simulated "
    f"junction is applied here, not by the tool.")


def main(subsets: str, low: str, high: str, data: str, truth: str) -> None:
  f = facts(subsets, low, high)
  pairs = [f"{n:,} read pairs" for n in f["pairs"]]
  head = r"""\toprule
reads from the & \multicolumn{3}{c}{%s} & \multicolumn{3}{c}{%s} \\
\cmidrule(lr){2-4}\cmidrule(lr){5-7}
deleted genome & %s & %s \\
 & %s & %s \\
\midrule""" % (pairs[0], pairs[1], HEAD, HEAD, UNDER, UNDER)
  print(r"{\footnotesize")
  print(r"\begin{longtable}{lcccccc}")
  print(r"\caption{%s}\\" % caption(f, data, truth))
  print(head)
  print(r"\endfirsthead")
  print(head)
  print(r"\endhead")
  for i, (name, title) in enumerate(PARTS):
    a = pd.read_csv(os.path.join(subsets, low, name), sep="\t")
    b = pd.read_csv(os.path.join(subsets, high, name), sep="\t")
    rows = a.merge(b, on="delvg_read_share", suffixes=("", "_high"))
    n = int(rows["samples"].iloc[0])
    if i:
      print(r"\midrule")
    print(r"\multicolumn{7}{l}{%s (%d)} \\" % (title, n))
    for _, r in rows.iterrows():
      high_row = pd.Series({k[:-5]: v for k, v in r.items()
                            if k.endswith("_high")})
      print(r"%d\%% & %s & %s \\" % (round(100 * r["delvg_read_share"]),
                                     cells(r), cells(high_row)))
  print(r"""\bottomrule
\end{longtable}
}""")


if __name__ == "__main__":
  args = docopt(__doc__)
  main(args["<subsets>"], args["<low>"], args["<high>"],
       args["--data"] or "the simulated subsets",
       args["--truth"] or "the dataset")
