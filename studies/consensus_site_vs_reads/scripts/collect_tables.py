#!/usr/bin/env python3
"""Gather the per-sample tables into the tables of the run.

Usage: collect_tables.py

Reads results/by_sample/<sample>/*.tsv and writes, under results/:
  samples.tsv          one row per sample: what the dataset says about
                       it, flucut's reads by class, the site in the
                       consensus of every arm, the site in the reads of
                       every class, and what the assembler called there
  consensus_motifs.tsv the motif of every arm and form of the consensus
  read_summary.tsv     the site in the reads of each class, per sample
  motifs_seen.tsv      every motif seen in a read of the spanning class,
                       with the reads and samples carrying it
  junctions.tsv        the deletion junctions placed on the consensus
  site_depth.tsv.gz, read_ends.tsv.gz, read_gaps.tsv.gz,
  irma_site.tsv.gz     depth, read ends, gaps inside reads and the
                       assembler's own tables around the site

A sample whose tables are not there yet is left out.
"""

import os

import pandas as pd
import run_files
from studylib.tables import read_frame
from studylib.tables import read_tsv


def read_many(samples, name):
  frames = []
  for sid in samples:
    path = run_files.by_sample(sid, name)
    if os.path.exists(path) and os.path.getsize(path) > 0:
      df = read_frame(path)
      if len(df):
        frames.append(df)
  return pd.concat(frames, ignore_index=True) if frames else pd.DataFrame()


def flucut_classes(directory, classes):
  """flucut's own counts of the reads it wrote, by class."""
  path = os.path.join(directory, "summary.tsv")
  if not os.path.exists(path):
    raise FileNotFoundError(f"flucut summary not found: {path}")
  row = read_tsv(path)[0]
  out = {"reads_written": int(row["reads_out"])}
  for cls in classes:
    columns = [f"out_{n}" for n in run_files.flucut_names(cls)
               if f"out_{n}" in row]
    if not columns:
      raise KeyError(f"{path}: no column out_{cls} (class {cls}); "
                     f"columns: {', '.join(row)}")
    out[cls] = int(row[columns[0]])
  return out


def yes_no(value):
  return "" if value == "" else ("yes" if value else "no")


def arm_columns(row, sid, arm, cons):
  c = cons[(cons.sample_id == sid) & (cons.arm == arm)
           & (cons.form == "plain")]
  a = cons[(cons.sample_id == sid) & (cons.arm == arm)
           & (cons.form == "amended")]
  low = arm.lower()
  row[f"motif_{low}"] = c.aa_motif.iloc[0] if len(c) else ""
  row[f"nt_{low}"] = c.nt_motif.iloc[0] if len(c) else ""
  row[f"reading_{low}"] = c.reading.iloc[0] if len(c) else ""
  row[f"shift_{low}"] = c.frame_shift.iloc[0] if len(c) else ""
  row[f"amended_{low}"] = a.reading.iloc[0] if len(a) else ""
  row[f"anchor_start_{low}"] = c.anchor_start.iloc[0] if len(c) else ""


def read_columns(row, sid, reads, site, conf):
  """What the reads of each class say about the site."""
  spanning_class = conf["reads"]["spanning"]
  min_spanning = int(conf["reads"]["min_spanning"])
  weak = float(conf["reads"]["weak_support"])
  r = reads[reads.sample_id == sid]
  taken = r[r["class"] == spanning_class]
  for cls in run_files.classes(conf):
    k = r[r["class"] == cls]
    row[f"spanning_{cls}"] = int(k.spanning.iloc[0]) if len(k) else ""
    row[f"on_segment_{cls}"] = int(k.reads_on_segment.iloc[0]) if len(k) \
        else ""
  if len(taken) and taken.spanning.iloc[0] >= min_spanning:
    row["truth"] = taken.site_majority.iloc[0]
    row["truth_support"] = float(taken.site_support.iloc[0])
    row["truth_motif"] = taken.motif_majority.iloc[0]
    row["truth_state"] = "weak" if row["truth_support"] < weak \
        else "established"
  else:
    row["truth"] = row["truth_motif"] = ""
    row["truth_support"] = ""
    row["truth_state"] = "no reads"
  for col in ("site_indel_rate", "control_indel_rate", "site_modal_length",
              "control_modal_length"):
    row[col] = (taken[col].iloc[0] if len(taken)
                and taken[col].iloc[0] != "" else "")
  # the reads against the bases the consensus of the first arm has at
  # the site: the window is site_nt bases of that consensus, so a modal
  # read length other than site_nt means the consensus has bases the
  # reads do not
  modal = row["site_modal_length"]
  if modal != "":
    row["reads_minus_consensus_nt"] = int(modal) - site.site_nt
    row["reads_shift"] = (int(modal) - site.site_nt) % 3
  else:
    row["reads_minus_consensus_nt"] = row["reads_shift"] = ""


def agreement(row, site, arms):
  """Whether the consensus of each arm carries the residues of the
  reads. An arm after the first is compared through the first, whose
  coordinates the reads were counted in, so the two agree only if their
  bases at the site are the same."""
  first = arms[0][0].lower()
  for arm, _, _ in arms:
    low = arm.lower()
    truth, motif = row["truth"], row[f"motif_{low}"]
    if not truth or not motif:
      row[f"agrees_{low}"] = ""
      continue
    before = motif.split("|")[0]
    same_residues = before[-len(truth):] == truth
    same_bases = low == first or \
        site_bases(row[f"nt_{low}"], site) == site_bases(row[f"nt_{first}"],
                                                         site)
    row[f"agrees_{low}"] = yes_no(bool(same_residues
                                       and row["reads_shift"] == 0
                                       and same_bases))


def site_bases(nt_motif, site):
  """The bases of the site proper in a motif of the consensus."""
  if not nt_motif:
    return ""
  return nt_motif[site.up_nt - site.site_nt:site.up_nt]


def depth_columns(row, sid, depth, conf):
  control = int(conf["reads"]["control_offset"])
  d = depth[depth.sample_id == sid]
  for cls in run_files.classes(conf):
    k = d[d["class"] == cls]
    here = k[k.offset == 0]
    far = k[k.offset == -control]
    row[f"depth_{cls}"] = int(here.depth.iloc[0]) if len(here) else 0
    row[f"depth_{cls}_control"] = int(far.depth.iloc[0]) if len(far) else 0


def start_columns(row, sid, ends, conf):
  window = int(conf["reads"]["start_window"])
  e = ends[(ends.sample_id == sid) & (ends.side == "start")]
  for cls in run_files.classes(conf):
    k = e[e["class"] == cls]
    after = k[(k.offset > 0) & (k.offset <= window)]
    row[f"starts_after_site_{cls}"] = int(after.reads.sum()) if len(k) else 0
    row[f"starts_on_segment_{cls}"] = int(k.reads.sum()) if len(k) else 0
    row[f"start_mode_{cls}"] = int(k.loc[k.reads.idxmax()].offset) \
        if len(k) else ""


def junction_columns(row, sid, junc):
  j = junc[junc.sample_id == sid] if len(junc) else junc
  if not len(j):
    row["junction_mode"] = ""
    row["junction_mode_reads"] = row["junction_reads_over_site"] = 0
    row["junction_reads"] = 0
    row["junction_share_over_site"] = ""
    return
  top = j.loc[j.reads.idxmax()]
  over = j[j.over_site == "yes"]
  row["junction_mode"] = f"{top.from_offset}..{top.to_offset}"
  row["junction_mode_reads"] = int(top.reads)
  row["junction_reads"] = int(j.reads.sum())
  row["junction_reads_over_site"] = int(over.reads.sum())
  row["junction_share_over_site"] = (
      row["junction_reads_over_site"] / row["junction_reads"]
      if row["junction_reads"] else "")


def irma_columns(row, sid, irma, arms, conf):
  """What IRMA itself called close to the site."""
  near = int(conf["irma"]["near"])
  for arm, _, _ in arms:
    k = irma[(irma.sample_id == sid) & (irma.arm == arm)] if len(irma) \
        else irma
    rows = k[k.offset.abs() <= near] if len(k) else k
    low = arm.lower()
    row[f"irma_insertion_{low}"] = " ".join(
        sorted(set(rows.called_insertion) - {""})) if len(rows) else ""
    row[f"irma_deletion_{low}"] = " ".join(
        sorted(set(rows.called_deletion) - {""})) if len(rows) else ""
    row[f"irma_variants_{low}"] = int(
        (rows.minority_allele != "").sum()) if len(rows) else 0


def sample_rows(ds, conf, site, done, cons, reads, depth, ends, junc, irma):
  arms = run_files.arms(conf)
  classes = run_files.classes(conf)
  columns = conf["sample_columns"]
  rows = []
  for sample in ds.samples:
    sid = sample["sample"]
    if sid not in done:
      continue
    row = {"sample_id": sid}
    for name, column in columns.items():
      row[name] = sample.get(column, "")
    counts = flucut_classes(sample["flucut_classes_dir"], classes)
    row.update(counts)
    written = counts["reads_written"]
    for cls in classes:
      row[f"{cls}_share"] = round(counts[cls] / written, 4) \
          if written else ""
    for arm, _, _ in arms:
      arm_columns(row, sid, arm, cons)
    read_columns(row, sid, reads, site, conf)
    agreement(row, site, arms)
    depth_columns(row, sid, depth, conf)
    start_columns(row, sid, ends, conf)
    junction_columns(row, sid, junc)
    irma_columns(row, sid, irma, arms, conf)
    rows.append(row)
  return pd.DataFrame(rows)


def write(path, df):
  tmp = path + ".tmp.gz" if path.endswith(".gz") else path + ".tmp"
  df.to_csv(tmp, sep="\t", index=False)
  os.replace(tmp, path)
  print(f"written: {path} ({len(df)} rows)")


def main():
  ds = run_files.dataset()
  conf = run_files.settings()
  site = run_files.site(conf)
  results = os.path.join(run_files.out(), "results")
  done = [s["sample"] for s in ds.samples
          if os.path.exists(run_files.by_sample(s["sample"],
                                                "read_summary.tsv"))
          and os.path.exists(run_files.by_sample(s["sample"],
                                                 "consensus_motifs.tsv"))]
  cons = read_many(done, "consensus_motifs.tsv")
  reads = read_many(done, "read_summary.tsv")
  depth = read_many(done, "site_depth.tsv")
  ends = read_many(done, "read_ends.tsv")
  gaps = read_many(done, "read_junctions.tsv")
  junc = read_many(done, "deletion_junctions.tsv")
  irma = read_many(done, "irma_site.tsv")
  motifs = read_many(done, "read_motifs.tsv")
  if not done or not len(reads):
    raise SystemExit("no sample has been read yet: run the steps "
                     "consensus and reads first")
  samples = sample_rows(ds, conf, site, set(done), cons, reads, depth, ends,
                        junc, irma)
  write(f"{results}/samples.tsv", samples)
  write(f"{results}/consensus_motifs.tsv", cons)
  write(f"{results}/read_summary.tsv", reads)
  write(f"{results}/junctions.tsv", junc)
  write(f"{results}/site_depth.tsv.gz", depth)
  write(f"{results}/read_ends.tsv.gz", ends)
  write(f"{results}/read_gaps.tsv.gz", gaps)
  write(f"{results}/irma_site.tsv.gz", irma)
  spanning = conf["reads"]["spanning"]
  seen = (motifs[motifs["class"] == spanning]
          .groupby("aa_motif", as_index=False)
          .agg(reads=("reads", "sum"), samples=("sample_id", "nunique"))
          .sort_values(["reads", "aa_motif"], ascending=[False, True]))
  write(f"{results}/motifs_seen.tsv", seen)


if __name__ == "__main__":
  main()
