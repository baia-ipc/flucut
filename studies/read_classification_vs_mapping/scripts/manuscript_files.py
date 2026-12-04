#!/usr/bin/env python3
"""
The tables of this evaluation as LaTeX, and its precision and recall
as one data file, for a manuscript, written from the result tables
(nothing in them is typed by hand). Which table of a manuscript each one
becomes is the manuscript's choice: they are named by their content, and
refer to each other by the labels they define.

Usage:
    manuscript_files.py <results_dir>

Writes, in manuscript/:
  end_calls.tex           the cross-table of the end calls; TPR, FPR,
                          precision and F1 of each class with their
                          intervals, over the ends the mapping
                          classifies; the ends it leaves undetermined
                          (label tab:end_calls)
  read_end_rows.tex       rows of a table of agreement: the read ends
  measures.tex            the definition of every measure (measures.tsv;
                          label tab:measures)
  site_distribution.tex   the distribution over all internal priming
                          sites, and the sites flucut misses (label
                          tab:site_distribution)
  end_call_precision_recall.tsv
                          TPR, FPR, precision and F1 pooled (all
                          samples, each chemistry, each segment), per
                          run and per sample and segment
"""

import os
import sys

import pandas as pd

from site_distribution import FAR_LABEL, NEAR, NEAR_LABEL
from studylib.tables import read_frame

# flucut's calls of an end, and the mapping's (which has no not located)
CALLS = ["terminal", "internal", "not located", "no primer"]
MAPPING_CALLS = ["terminal", "internal", "no primer"]
COLUMNS = MAPPING_CALLS + ["undetermined", "split otherwise",
                           "not influenza"]
READ_END_ROWS = [
    ("same_origin", "ends classified identically by both methods"),
    ("same_origin_5p", "\\quad 5$'$ ends only"),
    ("same_origin_3p", "\\quad 3$'$ ends only"),
    ("internal_5p_confirmed", "internal 5$'$ calls confirmed by the mapping"),
    ("internal_5p_confirmed_or_primer_seen",
     "\\quad counting ends without a mapped primer"),
    ("internal_5p_found", "internal 5$'$ ends of the mapping found"),
    ("terminal_5p_found", "terminal 5$'$ ends of the mapping found"),
    ("position_5p_within_20", "5$'$ positions agreeing within 20 bases")]


def number(n: float) -> str:
  return f"{int(n):,}"


def pct(x: float, low: int = 1) -> str:
  """A share as a percentage, with more decimals the closer it is to
  100%; `low`: the decimals below 99%."""
  if pd.isna(x):
    return "--"
  if x >= 1:
    return "100"
  v = x * 100
  decimals = 3 if v >= 99.9 else 2 if v >= 99 else low
  return f"{v:.{decimals}f}"


def with_interval(row: pd.Series, name: str, low: int = 1) -> str:
  return (f"{pct(row[name], low)} ({pct(row[name + '_low'], low)}--"
          f"{pct(row[name + '_high'], low)})")


def sample_count(results: str) -> int:
  return len(read_frame(f"{results}/samples.tsv", empty_is_missing=True))


def end_calls_table(results: str) -> str:
  matrix = read_frame(f"{results}/precision_recall/confusion_matrix.tsv",
                      empty_is_missing=True)
  pooled = read_frame(f"{results}/precision_recall/pooled.tsv",
                      empty_is_missing=True)
  pooled = pooled[pooled.stratum == "all samples"]
  excluded = read_frame(f"{results}/precision_recall/excluded.tsv",
                        empty_is_missing=True)
  excluded = excluded[excluded.stratum == "all samples"]
  runs = pooled.runs.max()
  samples = sample_count(results)
  lines = [
      "\\begin{table}[htbp]",
      "\\caption{The call flucut gives each read end against the call "
      f"of the mapping, pooled over the {samples} samples. "
      "The ends are paired by their place in the read. "
      "Above, the counts: one row per call of flucut, one column per "
      "call of the mapping, then the ends the mapping cannot classify "
      "(undetermined) and the ends not compared. Middle, TPR, FPR and "
      "precision of each class of the mapping over the ends it "
      "classifies (the first three columns; flucut's not-located ends, "
      "a class the mapping has not, count against its other calls and "
      "are not scored): TPR, of the ends the mapping calls c, "
      "those flucut calls c; FPR, of the ends the mapping calls another "
      "class, those flucut calls c; in brackets, precision over the ends "
      "the mapping calls terminal or internal. Below, the undetermined "
      "ends, excluded from every score, and flucut's calls of them. "
      "Intervals: 95\\% bootstrap over the "
      f"{runs} sequencing runs, the samples of a run resampled together, "
      "since they share library preparation, flow cell and basecalling. "
      "Definitions in Table~S3.}",
      "\\label{tab:end_calls}",
      "\\footnotesize",
      "\\setlength{\\tabcolsep}{3pt}",
      "\\begin{tabular}{lrrrrrr}",
      "\\toprule",
      " & \\multicolumn{3}{c}{call of the mapping} & & "
      "\\multicolumn{2}{c}{not compared} \\\\",
      "\\cmidrule(lr){2-4}\\cmidrule(lr){6-7}",
      "call of flucut & terminal & internal & no primer & "
      "undetermined & split otherwise$^a$ & not influenza$^b$ \\\\",
      "\\midrule"]
  for end, label in (("5'", "5$'$ ends (Uni12 side)"),
                     ("3'", "3$'$ ends (Uni13 side)")):
    lines.append(f"\\multicolumn{{7}}{{l}}{{\\textit{{{label}}}}}\\\\")
    for row in matrix[matrix.end == end].itertuples(index=False):
      values = dict(zip(matrix.columns, row))
      lines.append(f"{values['flucut']} & " + " & ".join(
          number(values[c]) for c in COLUMNS) + " \\\\")
  lines += [
      "\\bottomrule",
      "\\end{tabular}",
      "",
      "\\medskip",
      "\\begin{tabular}{lrrrr}",
      "\\toprule",
      "class & TPR & FPR & precision & F1 \\\\",
      "\\midrule"]
  for _, r in pooled.iterrows():
    lines.append(
        f"{tex_end(r['end'])} {r['class']} & "
        f"{with_interval(r, 'recall')} & {with_interval(r, 'fpr', 2)} & "
        f"{with_interval(r, 'precision')} "
        f"({pct(r['precision_primer_seen'], 1)}) & "
        f"{with_interval(r, 'f1')} \\\\")
  lines += [
      "\\bottomrule",
      "\\end{tabular}",
      "",
      "\\medskip",
      "\\begin{tabular}{lrrrrrr}",
      "\\toprule",
      " & & & \\multicolumn{4}{c}{call of flucut} \\\\",
      "\\cmidrule(lr){4-7}",
      "end & undetermined & share$^c$ & " + " & ".join(CALLS)
      + " \\\\",
      "\\midrule"]
  for _, r in excluded.iterrows():
    calls = " & ".join(number(r["flucut_" + c.replace(" ", "_")])
                       for c in CALLS)
    lines.append(f"{tex_end(r['end'])} & {number(r.excluded)} & "
                 f"{pct(r.excluded_share, 2)} & {calls} \\\\")
  lines += [
      "\\bottomrule",
      "\\end{tabular}",
      "",
      "\\smallskip",
      "$^a$ parts of reads which flucut writes in another number than the "
      "mapping's amplicons, or joined to an amplicon that does not map. "
      "$^b$ parts of reads that do not map to influenza. "
      "$^c$ of the paired ends at that side. "
      "Percentages.",
      "\\end{table}", ""]
  return "\n".join(lines)


def tex_end(end: str) -> str:
  """5' or 3' in LaTeX."""
  return end.replace("'", "$'$")


def read_end_rows(results: str) -> str:
  s = read_frame(f"{results}/summary_measures.tsv", empty_is_missing=True)
  s = s[s.set == "all samples"].set_index("measure")
  lines = []
  for measure, label in READ_END_ROWS:
    r = s.loc[measure]
    lines.append(f"{label} & {pct(r.pooled, 2)}\\% & {pct(r['median'], 2)}"
                 f"\\% & {pct(r.lowest, 1)}--{pct(r.highest, 1)}\\% \\\\")
  return "\n".join(lines) + "\n"


def sites_table(results: str) -> str:
  by_distance = read_frame(f"{results}/sites/agreement_by_distance.tsv",
                           empty_is_missing=True).set_index("sites")
  dist = read_frame(f"{results}/sites/distribution.tsv", empty_is_missing=True)
  recurrent = read_frame(f"{results}/sites/recurrent_read_by_read.tsv",
                         empty_is_missing=True)
  near, far = NEAR_LABEL, FAR_LABEL
  samples = sample_count(results)
  lines = [
      "\\begin{table}[htbp]",
      f"\\caption{{Agreement over all internal priming sites of the "
      f"{samples} samples. (A) Reads at a site counted by each method, for the "
      "sites the mapping assigns 50 reads or more (among the 200 largest "
      "of each sample), split by the distance of the site from the "
      f"segment terminus: within or beyond the terminal window of "
      f"{NEAR} template bases. (B) Read "
      "by read: of the ends the mapping calls internal at a site (50 or "
      "more, all sites of each sample), the share flucut calls internal "
      "at the same place (its probe within 20 bases). (C) The largest "
      "sites flucut misses, merged over the samples.}",
      "\\label{tab:site_distribution}",
      "\\footnotesize",
      "\\setlength{\\tabcolsep}{3pt}",
      "\\begin{tabular}{lrrrrr}",
      "\\toprule",
      "\\multicolumn{6}{l}{\\textit{(A) reads at the site, flucut against "
      "the mapping}}\\\\",
      "sites & number & within 20\\% & below half & below a tenth & "
      "above double \\\\",
      "\\midrule"]
  for key, label in ((far, f"beyond {NEAR} bases"),
                     (near, f"within {NEAR} bases"), ("all sites", "all")):
    if key not in by_distance.index:
      lines.append(f"{label} & 0 & " + " & ".join(["--"] * 4) + " \\\\")
      continue
    r = by_distance.loc[key]
    n = r.sites_from_50_reads
    cells = [f"{int(r[c])} ({r[c] / n * 100:.1f}\\%)" for c in
             ("within_20_percent", "below_half", "below_tenth",
              "above_double")]
    lines.append(f"{label} & {int(n)} & " + " & ".join(cells) + " \\\\")
  lines += [
      "\\midrule",
      "\\multicolumn{6}{l}{\\textit{(B) share of the mapping's ends "
      "found at the site}}\\\\",
      f"share found & \\multicolumn{{2}}{{r}}{{5$'$, beyond {NEAR} bases}} & "
      f"\\multicolumn{{2}}{{r}}{{3$'$, beyond {NEAR} bases}} & "
      f"within {NEAR} bases \\\\",
      "\\midrule"]
  five, three = "5'", "3'"
  for label in reversed(list(dict.fromkeys(dist.share_found))):
    d = dist[dist.share_found == label]
    far5 = int(d[(d.end == five) & (d.place == far)].sites.sum())
    far3 = int(d[(d.end == three) & (d.place == far)].sites.sum())
    close = int(d[d.place == near].sites.sum())
    tex = label.replace("%", "\\%")
    lines.append(f"{tex} & \\multicolumn{{2}}{{r}}{{{far5}}} & "
                 f"\\multicolumn{{2}}{{r}}{{{far3}}} & {close} \\\\")
  missed = recurrent[(recurrent.found_share < 0.5)
                     & (recurrent.ends_mapping >= 5000)]
  lines += [
      "\\midrule",
      "\\multicolumn{6}{l}{\\textit{(C) sites with 5,000 ends or more, "
      "less than half found}}\\\\",
      "site & samples & ends, mapping & found & not located & "
      "distance$^a$ \\\\",
      "\\midrule"]
  for _, r in missed.iterrows():
    end = r.end.replace("'", "$'$")
    distance = f"$>${NEAR}" if r.mapping_distance > NEAR else \
        str(int(r.mapping_distance))
    lines.append(f"{r.segment} {end} {int(r.position)} & {r.samples} & "
                 f"{number(r.ends_mapping)} & "
                 f"{number(r['internal, same place'])} & "
                 f"{number(r['not located'])} & {distance} \\\\")
  lines += [
      "\\bottomrule",
      "\\end{tabular}",
      "",
      "\\smallskip",
      "$^a$ template bases from the terminus. Positions are on the "
      "mapping's reference.",
      "\\end{table}", ""]
  return "\n".join(lines)


def measures_table(results: str) -> str:
  """The definition of every measure of measures.tsv."""
  measures = read_frame(f"{results}/measures.tsv", empty_is_missing=True)
  lines = [
      "\\begin{table}[htbp]",
      "\\caption{Definition of each measure of agreement between flucut "
      "and the",
      "mapping-based check. An end is one end of one amplicon; an",
      "amplicon is one read, or one part of a read that held several.}",
      "\\label{tab:measures}",
      "\\footnotesize",
      "\\begin{longtable}{p{4.4cm}p{10.4cm}}",
      "\\toprule",
      "measure & meaning \\\\",
      "\\midrule",
      "\\endhead"]
  for r in measures.itertuples():
    name = r.measure.replace("_", "\\_")
    meaning = r.meaning.replace("%", "\\%").replace("_", "\\_")
    lines.append(f"\\texttt{{{name}}} & {meaning} \\\\")
  lines += ["\\bottomrule", "\\end{longtable}", "\\end{table}", ""]
  return "\n".join(lines)


def data_file(results: str) -> pd.DataFrame:
  pooled = read_frame(f"{results}/precision_recall/pooled.tsv",
                      empty_is_missing=True)
  pooled.insert(0, "level", "pooled")
  runs = read_frame(f"{results}/precision_recall/per_run.tsv",
                    empty_is_missing=True)
  runs.insert(0, "level", "run")
  runs.insert(1, "stratum", "run")
  runs = runs.rename(columns={"run": "group"})
  samples = read_frame(f"{results}/precision_recall/per_sample.tsv",
                       empty_is_missing=True)
  samples.insert(0, "level", "sample")
  samples.insert(1, "stratum", "sample")
  samples = samples.rename(columns={"sample_id": "group"})
  table = pd.concat([pooled, runs, samples], ignore_index=True)
  first = ["level", "stratum", "group", "run", "chemistry", "segment",
           "end", "class", "samples", "runs"]
  first = [c for c in first if c in table]
  return table[first + [c for c in table.columns if c not in first]]


def main(results: str) -> None:
  out = f"{results}/manuscript"
  os.makedirs(out, exist_ok=True)
  with open(f"{out}/end_calls.tex", "w") as handle:
    handle.write(end_calls_table(results))
  with open(f"{out}/read_end_rows.tex", "w") as handle:
    handle.write(read_end_rows(results))
  with open(f"{out}/measures.tex", "w") as handle:
    handle.write(measures_table(results))
  with open(f"{out}/site_distribution.tex", "w") as handle:
    handle.write(sites_table(results))
  data_file(results).to_csv(
      f"{out}/end_call_precision_recall.tsv", sep="\t", index=False)
  print(f"manuscript files written to {out}")


if __name__ == "__main__":
  if len(sys.argv) != 2:
    sys.exit(__doc__)
  main(sys.argv[1])
