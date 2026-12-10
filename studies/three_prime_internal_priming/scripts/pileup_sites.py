#!/usr/bin/env python3
"""
Base-by-base pileups over the primer footprint of the recurrent 3'
internal priming sites: the reads that end at a site with a primer
against the reads that span it, in the untrimmed IRMA alignment of each
sample, with the primer's fit to the template and the share of soft-clips.

A site is recurrent when it lies beyond the terminal window (the places of
site_places.py) and is found in at least MIN_SAMPLES samples or has at least
MIN_READS reads. The five samples with most reads at each site are examined.

Usage:
    pileup_sites.py [-j <workers>] <samples.tsv> <listed_sites.tsv> <out_dir>

Input: samples.tsv has the columns sample, irma_untrimmed_dir and
classifier_dir (the classifier's reads.tsv.gz, classifier_summary.json
and references.fasta, on which the sites lie).
Output (<out_dir>): recurrent_3p_pileups.tsv (counts per position),
recurrent_3p_site_samples.tsv (one row per site and sample) and
recurrent_3p_sites_summary.tsv (one row per recurrent site).
"""

import argparse
import collections
import concurrent.futures
import json
import os

import pandas as pd
import pysam
from Bio import SeqIO

from irma_coords import (classifier_references, find_irma_file,
                         ref_to_irma_map)
from pileup_calls import irma_call, mismatch_profile, primers_of
from site_places import require_far_sites, require_rows

MIN_SAMPLES = 50
MIN_READS = 1000
SAMPLES_PER_SITE = 5
# the reads that end at a site (right end within END_WINDOW of it, with a
# primer) and those that span it (start before, end after)
END_WINDOW = 5
SPAN_BEFORE, SPAN_AFTER = 10, 20
PILEUP_LEN = 14          # bases from the site pileups are compared over
MIN_END, MIN_THROUGH = 5, 20   # reads to compare a column
SITE_KEY = ["gene", "reference", "site_position"]


def recurrent_sites(sites: pd.DataFrame):
  """The far 3' sites of all samples and the recurrent ones among them."""
  three = sites[sites["end"] == "3'"]
  require_rows(three, "3' sites in the table of listed sites")
  far = require_far_sites(three).copy()
  g = far.groupby(SITE_KEY).agg(
    samples=("sample_id", "nunique"),
    reads_mapping=("reads_mapping", "sum"),
    reads_flucut=("reads_flucut", "sum"),
    max_reads=("reads_mapping", "max"),
    n_ge_100=("reads_mapping", lambda s: (s >= 100).sum()),
  ).reset_index()
  sel = g[(g["samples"] >= MIN_SAMPLES) | (g["reads_mapping"] >= MIN_READS)]
  sel = sel.sort_values(["samples", "reads_mapping"],
                        ascending=[False, False])
  return far, sel


def targets_by_sample(far: pd.DataFrame, sel: pd.DataFrame) -> dict:
  targets = collections.defaultdict(list)
  for _, site in sel.iterrows():
    sub = far[(far["gene"] == site["gene"]) &
              (far["reference"] == site["reference"]) &
              (far["site_position"] == site["site_position"])]
    for _, r in sub.sort_values("reads_mapping", ascending=False).head(
        SAMPLES_PER_SITE).iterrows():
      targets[r["sample_id"]].append(r.to_dict())
  return targets


def primer_rows(sites: list, summary: dict, primers: dict) -> list:
  """The primer and template of the classifier's site nearest each site
  of the sample (the one with most reads within 2 bases)."""
  right = [x for x in summary["internal_sites"] if x["side"] == "right"]
  rows = []
  for st in sites:
    best = None
    for x in right:
      if (x["reference"] == st["reference"] and
          abs(x["position"] - int(st["position"])) <= 2):
        if best is None or x["reads"] > best["reads"]:
          best = x
    if best:
      prof = mismatch_profile(primers.get(best["primer"], ""),
                              best["template"])
      key = (st["gene"], st["reference"], int(st["site_position"]))
      rows.append((key, {"primer": best["primer"],
                         "template": best["template"], **prof}))
  return rows


def read_classes(reads_path: str, refs: set) -> pd.DataFrame:
  rdf = pd.read_csv(
    reads_path, sep="\t", keep_default_na=False,
    usecols=["read", "reference", "left_position", "right_position",
             "right_primer", "right_origin"], low_memory=False)
  rdf = rdf[rdf["reference"].isin(refs)].copy()
  rdf["lp"] = pd.to_numeric(rdf["left_position"], errors="coerce")
  rdf["rp"] = pd.to_numeric(rdf["right_position"], errors="coerce")
  return rdf


def base_at(pr) -> str:
  return "-" if pr.is_del else pr.alignment.query_sequence[
    pr.query_position].upper()


def count_columns(bam_path, contig, lo, hi, inv_map, end_primed, through):
  """Base counts per reference position for the end-primed and the
  spanning reads, and the soft-clip counts of the end-primed reads."""
  end_counts = collections.defaultdict(collections.Counter)
  thr_counts = collections.defaultdict(collections.Counter)
  clipped = total = 0
  seen = set()
  with pysam.AlignmentFile(bam_path) as bam:
    for col in bam.pileup(contig, max(0, lo), hi, truncate=True,
                          stepper="nofilter", max_depth=10**8,
                          min_base_quality=0, ignore_overlaps=False):
      rp = inv_map.get(col.reference_pos + 1)
      if rp is None:
        continue
      for pr in col.pileups:
        a = pr.alignment
        if a.is_secondary or a.is_supplementary or pr.is_refskip:
          continue
        qn = a.query_name
        if qn in end_primed:
          end_counts[rp][base_at(pr)] += 1
          if qn not in seen:
            seen.add(qn)
            total += 1
            if a.cigartuples and a.cigartuples[-1][0] == 4 and \
               a.cigartuples[-1][1] >= 3:
              clipped += 1
        elif qn in through:
          thr_counts[rp][base_at(pr)] += 1
  return end_counts, thr_counts, clipped, total


def compare_columns(pos, end_counts, thr_counts):
  """Per position from the site: the rows of the pileup table and the
  number of positions whose calls differ, the largest excess of other
  bases in the end-primed reads, the most end-primed reads in a column
  and the depths of the spanning reads."""
  rows, differ, max_frac, n_end_max, depths = [], 0, 0.0, 0, []
  for rp in range(pos, pos + PILEUP_LEN):
    ec = end_counts.get(rp, collections.Counter())
    tc = thr_counts.get(rp, collections.Counter())
    ne, nt = sum(ec.values()), sum(tc.values())
    n_end_max = max(n_end_max, ne)
    if nt > 0:
      depths.append(nt)
    if ne >= MIN_END and nt >= MIN_THROUGH:
      differ += irma_call(ec) != irma_call(tc)
      top = tc.most_common(1)[0][0]
      end_diff = sum(v for k, v in ec.items() if k != top) / ne
      thr_diff = sum(v for k, v in tc.items() if k != top) / nt
      max_frac = max(max_frac, end_diff - thr_diff)
    rows.append({"ref_pos": rp, "offset_from_site": rp - pos,
                 "n_end": ne, "end_call": irma_call(ec),
                 "end_counts": dict(ec), "n_through": nt,
                 "through_call": irma_call(tc), "through_counts": dict(tc)})
  return rows, differ, max_frac, n_end_max, depths


def process_sample(args: tuple) -> tuple[list, list, list]:
  sid, site_list, row = args
  classifier = row["classifier_dir"]
  refs = classifier_references(classifier)
  summary_path = os.path.join(classifier, "classifier_summary.json")
  with open(summary_path) as f:
    summary = json.load(f)
  pinfo = primer_rows(site_list, summary, primers_of(summary_path))
  rdf = read_classes(os.path.join(classifier, "reads.tsv.gz"),
                     {st["reference"] for st in site_list})
  pileup_rows, site_sample_rows = [], []
  for st in site_list:
    gene, ref_id = st["gene"], st["reference"]
    pos, spos = int(st["position"]), int(st["site_position"])
    base = {"gene": gene, "reference": ref_id, "site_position": spos,
            "sample_id": sid, "reads_mapping": int(st["reads_mapping"])}
    fasta = find_irma_file(row["irma_untrimmed_dir"], gene, "fasta")
    bam = find_irma_file(row["irma_untrimmed_dir"], gene, "bam")
    if not fasta or not bam:
      continue
    rec = next(SeqIO.parse(fasta, "fasta"))
    cmap = ref_to_irma_map(refs[ref_id], str(rec.seq).upper())
    win = {rp: cmap.get(rp) for rp in range(pos - 2, pos + 16)}
    mapped = [v for v in win.values() if v is not None]
    if not mapped:
      site_sample_rows.append({
        **base, "status": "outside_irma_cds", "n_end_bam": 0,
        "n_through_bam": 0, "pos_differing_call": 0, "max_diff_frac": 0.0,
        "softclip_gt3_frac": 0.0})
      continue
    inv_map = {v: k for k, v in win.items() if v is not None}
    sub = rdf[rdf["reference"] == ref_id]
    end_primed = set(sub[sub["rp"].between(pos - END_WINDOW,
                                           pos + END_WINDOW) &
                         (sub["right_primer"] != ".")]["read"])
    through = set(sub[(sub["lp"] < pos - SPAN_BEFORE) &
                      (sub["rp"] > pos + SPAN_AFTER)]["read"])
    ec, tc, clipped, total = count_columns(
      bam, rec.id, min(mapped) - 1, max(mapped), inv_map, end_primed,
      through)
    rows, differ, max_frac, n_end, depths = compare_columns(pos, ec, tc)
    for r in rows:
      pileup_rows.append({**{k: base[k] for k in SITE_KEY + ["sample_id"]},
                          **r})
    site_sample_rows.append({
      **base, "status": "assessed", "n_end_bam": n_end,
      "n_through_bam": int(pd.Series(depths).median()) if depths else 0,
      "pos_differing_call": differ, "max_diff_frac": round(max_frac, 4),
      "softclip_gt3_frac": round(clipped / total, 4) if total else 0.0})
  return pileup_rows, site_sample_rows, pinfo


def summary_table(sel, ss_df, primer_info) -> pd.DataFrame:
  rows = []
  for _, site in sel.iterrows():
    key = (site["gene"], site["reference"], int(site["site_position"]))
    sub = ss_df[(ss_df["gene"] == key[0]) & (ss_df["reference"] == key[1]) &
                (ss_df["site_position"] == key[2])] if len(ss_df) else ss_df
    assessed = sub[sub["status"] == "assessed"] if len(sub) else sub
    pinfo = primer_info.get(key, [])
    p0 = collections.Counter(
      x["primer"] for x in pinfo).most_common(1)[0][0] if pinfo else ""
    rep = next((x for x in pinfo if x["primer"] == p0), {})
    rows.append({
      "gene": key[0], "reference": key[1], "site_position": key[2],
      "samples": int(site["samples"]),
      "reads_mapping": int(site["reads_mapping"]),
      "reads_flucut": int(site["reads_flucut"]),
      "max_reads": int(site["max_reads"]),
      "n_ge_100": int(site["n_ge_100"]),
      "primer": f"Uni{p0}" if p0 else "",
      "template_5to3": rep.get("template", ""),
      "mm_total": rep.get("mm_total"), "mm_5p_half": rep.get("mm_5p_half"),
      "mm_3p_half": rep.get("mm_3p_half"),
      "mm_last4_3p": rep.get("mm_last4_3p"),
      "samples_assessed": len(assessed),
      "samples_outside_cds": int((sub["status"] == "outside_irma_cds").sum())
      if len(sub) else 0,
      "total_end_bam": int(assessed["n_end_bam"].sum()) if len(assessed)
      else 0,
      "any_pos_diff_call": int(assessed["pos_differing_call"].sum())
      if len(assessed) else 0,
      "max_diff_frac": float(assessed["max_diff_frac"].max())
      if len(assessed) else 0.0,
      "max_softclip_gt3_frac": float(assessed["softclip_gt3_frac"].max())
      if len(assessed) else 0.0,
    })
  return pd.DataFrame(rows)


def main(samples, sites_path, out_dir, workers=4) -> None:
  os.makedirs(out_dir, exist_ok=True)
  samples_df = pd.read_csv(samples, sep="\t", keep_default_na=False)
  rows = {r["sample"]: r.to_dict() for _, r in samples_df.iterrows()}
  sites = pd.read_csv(sites_path, sep="\t", keep_default_na=False)
  far, sel = recurrent_sites(sites)
  tasks = [(sid, slist, rows[sid]) for sid, slist in
           sorted(targets_by_sample(far, sel).items())]
  print(f"{len(sel)} recurrent sites; {len(tasks)} samples", flush=True)
  pileup_rows, site_sample_rows = [], []
  primer_info = collections.defaultdict(list)
  with concurrent.futures.ProcessPoolExecutor(max_workers=workers) as ex:
    for i, (pr, ssr, pir) in enumerate(ex.map(process_sample, tasks), 1):
      pileup_rows.extend(pr)
      site_sample_rows.extend(ssr)
      for k, v in pir:
        primer_info[k].append(v)
      if i % 10 == 0 or i == len(tasks):
        print(f"  {i}/{len(tasks)} samples", flush=True)
  ss_df = pd.DataFrame(site_sample_rows)
  pd.DataFrame(pileup_rows).to_csv(
    os.path.join(out_dir, "recurrent_3p_pileups.tsv"), sep="\t", index=False)
  ss_df.to_csv(os.path.join(out_dir, "recurrent_3p_site_samples.tsv"),
               sep="\t", index=False)
  summary_table(sel, ss_df, primer_info).to_csv(
    os.path.join(out_dir, "recurrent_3p_sites_summary.tsv"), sep="\t",
    index=False)


if __name__ == "__main__":
  ap = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
  ap.add_argument("-j", "--workers", type=int, default=4)
  for name in ("samples", "sites", "out_dir"):
    ap.add_argument(name)
  a = ap.parse_args()
  main(a.samples, a.sites, a.out_dir, a.workers)
