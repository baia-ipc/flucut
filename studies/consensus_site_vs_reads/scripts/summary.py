#!/usr/bin/env python3
"""The measured quantities of the run, in one table.

Usage: summary.py

Reads results/samples.tsv and results/consensus_motifs.tsv and writes
results/summary.tsv: one row per measured quantity, with the group it is
measured over (an arm, a reading, a class of reads, a chemistry), the
number of samples it is measured over and the value.
"""

import numpy as np
import pandas as pd
import run_files
from studylib.tables import write_tsv

COLUMNS = ["measure", "group", "samples", "value"]


def number(x, digits=4):
  if x is None or (isinstance(x, float) and np.isnan(x)):
    return ""
  if isinstance(x, float):
    return round(x, digits)
  return x


class Summary:
  def __init__(self):
    self.rows = []

  def add(self, measure, group, samples, value):
    self.rows.append({"measure": measure, "group": group,
                      "samples": "" if samples is None else int(samples),
                      "value": number(value)})

  def median(self, measure, group, series):
    s = pd.to_numeric(pd.Series(series).replace("", np.nan),
                      errors="coerce").dropna()
    self.add(measure, group, len(s), float(s.median()) if len(s) else None)


def readings(out, s, arms):
  for arm, _, _ in arms:
    low = arm.lower()
    for reading, n in s[f"reading_{low}"].value_counts().sort_index().items():
      out.add("consensus readings of the site", f"arm {arm}: {reading}",
              len(s), int(n))
    out.add("distinct motifs in the consensus", f"arm {arm}", len(s),
            int(s[f"motif_{low}"].nunique()))
    known = s[s[f"agrees_{low}"] != ""]
    out.add("consensus differs from the reads", f"arm {arm}", len(known),
            int((known[f"agrees_{low}"] == "no").sum()))
  first = arms[0][0].lower()
  for arm, _, _ in arms[1:]:
    low = arm.lower()
    changed = s[s[f"reading_{first}"] != s[f"reading_{low}"]]
    out.add("reading changed between the arms", f"{arms[0][0]} to {arm}",
            len(s), len(changed))
    for name, before, after in (
        ("frameshift gone", "frameshifted", False),
        ("frameshift appeared", "frameshifted", True)):
      if after:
        n = int(((s[f"reading_{first}"] != before)
                 & (s[f"reading_{low}"] == before)).sum())
      else:
        n = int(((s[f"reading_{first}"] == before)
                 & (s[f"reading_{low}"] != before)).sum())
      out.add(f"reading changed between the arms: {name}",
              f"{arms[0][0]} to {arm}", len(s), n)


def against_reads(out, s, conf):
  spanning = conf["reads"]["spanning"]
  for state, n in s.truth_state.value_counts().sort_index().items():
    out.add("motif of the reads", state, len(s), int(n))
  diff = pd.to_numeric(s.reads_minus_consensus_nt.replace("", np.nan),
                       errors="coerce").dropna()
  for k, n in diff.value_counts().sort_index().items():
    out.add("bases the reads have more (+) or fewer (-) than the consensus",
            f"{int(k):+d}", len(diff), int(n))
  out.median("reads of the spanning class over the site", spanning,
             s[f"spanning_{spanning}"])
  out.median("reads with an insertion or a deletion at the site", "all",
             s.site_indel_rate)
  out.median("reads with an insertion or a deletion in the control window",
             "all", s.control_indel_rate)


def by_reading(out, s, arms, conf):
  """The same measures in the samples whose consensus reads each way,
  over all samples and within each chemistry."""
  first = arms[0][0].lower()
  spanning = conf["reads"]["spanning"]
  groups = [("all samples", s)]
  if "chemistry" in s.columns:
    groups += [(f"chemistry {c}", g) for c, g in s.groupby("chemistry")]
  measures = [("reads over the site", f"spanning_{spanning}"),
              ("reads with an insertion or a deletion at the site",
               "site_indel_rate"),
              ("reads with an insertion or a deletion in the control window",
               "control_indel_rate")]
  classes = run_files.classes(conf)
  measures += [(f"share of the reads of class {c}", f"{c}_share")
               for c in classes]
  for name, group in groups:
    for reading, part in group.groupby(f"reading_{first}"):
      out.add("samples by the reading of the consensus",
              f"{name}, {reading}", len(group), len(part))
      for measure, column in measures:
        if column in part.columns:
          out.median(f"median {measure}", f"{name}, {reading}", part[column])


def by_class(out, s, conf):
  classes = run_files.classes(conf)
  control = int(conf["reads"]["control_offset"])
  window = int(conf["reads"]["start_window"])
  for cls in classes:
    here = pd.to_numeric(s[f"depth_{cls}"], errors="coerce")
    there = pd.to_numeric(s[f"depth_{cls}_control"], errors="coerce")
    out.median("median depth at the site", cls, here)
    out.median(f"median depth {control} bases upstream", cls, there)
    out.median("median depth at the site over the depth upstream", cls,
               here / there.replace(0, np.nan))
    out.median("median reads of the class over the site", cls,
               s[f"spanning_{cls}"])
    share = (pd.to_numeric(s[f"starts_after_site_{cls}"], errors="coerce")
             / pd.to_numeric(s[f"starts_on_segment_{cls}"],
                             errors="coerce").replace(0, np.nan))
    out.median(f"median share of the reads beginning within {window} "
               f"bases after the site", cls, share)


def junctions(out, s):
  reads = pd.to_numeric(s.junction_reads, errors="coerce").fillna(0)
  with_junctions = s[reads > 0]
  out.add("samples with a deletion junction", "all", len(s),
          len(with_junctions))
  out.median("median share of the junction reads whose deletion covers "
             "the site", "all", with_junctions.junction_share_over_site)


def irma(out, s, cons, arms, conf):
  near = int(conf["irma"]["near"])
  for arm, _, _ in arms:
    low = arm.lower()
    out.add(f"samples with an insertion called within {near} bases of the "
            f"site", f"arm {arm}", len(s),
            int((s[f"irma_insertion_{low}"] != "").sum()))
    out.add(f"samples with a deletion called within {near} bases of the "
            f"site", f"arm {arm}", len(s),
            int((s[f"irma_deletion_{low}"] != "").sum()))
    out.add(f"samples with a variant called within {near} bases of the "
            f"site", f"arm {arm}", len(s),
            int((pd.to_numeric(s[f"irma_variants_{low}"],
                               errors="coerce") > 0).sum()))
    if len(cons):
      plain = cons[(cons.arm == arm)
                   & (cons.form == "plain")].set_index("sample_id")
      amended = cons[(cons.arm == arm)
                     & (cons.form == "amended")].set_index("sample_id")
      both = plain.index.intersection(amended.index)
      out.add("samples whose amended consensus is as long as the plain one",
              f"arm {arm}", len(both),
              int((plain.loc[both].length == amended.loc[both].length).sum()))


def by_run(out, s, arms):
  if "run" not in s.columns:
    return
  first = arms[0][0].lower()
  bad = s[s[f"reading_{first}"] == "frameshifted"]
  counts = bad.run.value_counts()
  out.add("runs", "all", len(s), int(s.run.nunique()))
  out.add("runs with a frameshifted sample", f"arm {arms[0][0]}",
          int(s.run.nunique()), int(len(counts)))
  out.add("runs with more than one frameshifted sample",
          f"arm {arms[0][0]}", int(s.run.nunique()),
          int((counts > 1).sum()))


def multibasic(out, s, site, arms):
  first = arms[0][0].lower()
  told = s[(s[f"reading_{first}"] == "frameshifted") & (s.truth != "")]
  out.add("frameshifted samples with a motif from the reads",
          f"arm {arms[0][0]}",
          int((s[f"reading_{first}"] == "frameshifted").sum()), len(told))
  out.add("frameshifted samples whose reads read multibasic",
          f"arm {arms[0][0]}", len(told),
          int(sum(site.is_multibasic(t) for t in told.truth)))


def main():
  conf = run_files.settings()
  site = run_files.site(conf)
  arms = run_files.arms(conf)
  results = f"{run_files.out()}/results"
  s = pd.read_csv(f"{results}/samples.tsv", sep="\t", keep_default_na=False)
  cons = pd.read_csv(f"{results}/consensus_motifs.tsv", sep="\t",
                     keep_default_na=False)
  out = Summary()
  out.add("samples", "all", len(s), len(s))
  readings(out, s, arms)
  against_reads(out, s, conf)
  by_reading(out, s, arms, conf)
  by_class(out, s, conf)
  junctions(out, s)
  irma(out, s, cons, arms, conf)
  by_run(out, s, arms)
  multibasic(out, s, site, arms)
  write_tsv(f"{results}/summary.tsv", out.rows, COLUMNS)


if __name__ == "__main__":
  main()
