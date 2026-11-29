#!/usr/bin/env python3
# (c) 2026 Giorgio Gonnella
"""Reads called deletion reads under each rule, from the output of
deletion-reads score-rules on a simulated ladder.

Reads of complete amplicons (kind full) only. Printed: the share of the
reads of genomes with a deletion that a rule calls deletion reads, by
deletion length; the same by error rate for the lengths 40 to 70; and
the reads of complete genomes a rule calls deletion reads (false calls),
by genome and segment.

Usage: deletion-reads summarize-ladder <prefix of scores.classes.tsv>
    <references.fasta>...
  e.g. deletion-reads summarize-ladder ladder/scores flu-ab-references.fasta
Needs pandas; the segment is the segment of the genome of the truth.
"""
import sys
import pandas as pd

pd.set_option("display.width", 200)
pd.set_option("display.max_columns", 20)
d = pd.read_csv(sys.argv[1] + ".classes.tsv", sep="\t", keep_default_na=False,
                dtype={"deletion": str})
d = d[d.kind == "full"].copy()
d["called"] = d.category == "deletion"


def share(x, by):
  g = x.groupby(by + ["rule"]).apply(
      lambda t: t.reads[t.called].sum() / t.reads.sum(), include_groups=False)
  return g.unstack("rule").round(3)


di = d[d.origin == "di"].copy()
di["deletion"] = di.deletion.astype(int)
print("share of the reads of genomes with a deletion called deletion reads")
print(share(di, ["deletion"]))
print("\nsame, deletions of 40 to 70 bases, by error rate")
print(share(di[di.deletion.between(40, 70)], ["error_rate"]))
fu = d[d.origin == "full"]
print("\nreads of complete genomes called deletion reads, of all such reads")
print(fu.groupby("rule").apply(
    lambda t: f"{t.reads[t.called].sum()} of {t.reads.sum()}",
    include_groups=False))
print("\nof these, by genome and the segment of the genome (its record)")
x = fu[fu.called].groupby(["rule", "genome", "segment"]).reads.sum()
print(x[x > 0])
