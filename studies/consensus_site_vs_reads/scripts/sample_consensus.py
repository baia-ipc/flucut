#!/usr/bin/env python3
"""The site in the consensus of each arm of one sample.

Usage: sample_consensus.py <sample>

Writes, under results/by_sample/<sample>/:
  consensus_motifs.tsv   one row per arm and per form of the consensus
                         (plain, amended): where the anchor begins, the
                         motif as nucleotides and as amino acids, stop
                         codons in the frame, and how the motif reads;
  irma_site.tsv          IRMA's coverage, called insertions and
                         deletions and variants in a window around the
                         site, for every arm;
  deletion_junctions.tsv the deletion junctions of the mapping check placed
                         on the consensus of the first arm, with the
                         side of the site each falls on.
"""

import os
import sys

import junctions as jc
import run_files
import site_motif as sm
from irma_before_after.irma_output import IrmaRun
from studylib.tables import write_tsv

MOTIF_COLUMNS = ["sample_id", "arm", "form", "length", "orf_start",
                 "anchor_start", "nt_motif", "aa_motif", "frame_shift",
                 "shifted_reading", "stops_in_motif", "basic_run", "reading"]
SITE_COLUMNS = ["sample_id", "arm", "position", "offset", "depth",
                "consensus", "consensus_count", "deletions",
                "consensus_quality", "minority_allele", "minority_fraction",
                "called_insertion", "called_deletion"]
JUNCTION_COLUMNS = ["sample_id", "from", "to", "from_offset", "to_offset",
                    "reads", "over_site"]


def motif_rows(sid, arm, run, site):
  """One row per form of the consensus of an arm, and where the anchor
  begins in its plain consensus."""
  rows = []
  plain = run.plain(site.segment)
  start = site.anchor_start(plain)
  for form, seq in (("plain", plain),
                    ("amended", run.amended(site.segment))):
    if not seq:
      rows.append({"sample_id": sid, "arm": arm, "form": form,
                   "reading": "truncated"})
      continue
    # the amended consensus is derived from the plain one, but IRMA
    # applies called indels to it, so the anchor is searched again
    s = start if form == "plain" else site.anchor_start(seq)
    nt, aa = site.motif_at(seq, s)
    shift = site.frame_shift(seq, s)
    rows.append({
        "sample_id": sid, "arm": arm, "form": form, "length": len(seq),
        "orf_start": site.orf_start(seq) or "", "anchor_start": s or "",
        "nt_motif": nt or "", "aa_motif": aa or "",
        "frame_shift": "" if shift is None else shift,
        "shifted_reading": site.shifted_reading(seq, s),
        "stops_in_motif": sm.stops(aa), "basic_run": site.basic_run(aa),
        "reading": site.reading(aa, nt, shift)})
  return rows, start


def site_rows(sid, arm, run, site, start, window):
  """IRMA's tables in a window around the site."""
  if start is None:
    return []
  cov = run.coverage(site.segment)
  var = run.variants(site.segment)
  ins = {p: f"{s}:{f:.3f}" for p, s, f in run.insertions(site.segment)}
  dele = {p: f"{n}:{f:.3f}" for p, n, f in run.deletions(site.segment)}
  rows = []
  for pos in range(start - window, start + window + 1):
    if pos not in cov:
      continue
    depth, base, count, dels, quality = cov[pos]
    allele, fraction = var.get(pos, ("", ""))
    rows.append({
        "sample_id": sid, "arm": arm, "position": pos, "offset": pos - start,
        "depth": depth, "consensus": base, "consensus_count": count,
        "deletions": dels, "consensus_quality": f"{quality:.1f}",
        "minority_allele": allele,
        "minority_fraction": f"{fraction:.4f}" if fraction != "" else "",
        "called_insertion": ins.get(pos, ""),
        "called_deletion": dele.get(pos, "")})
  return rows


def junction_rows(sid, sample, run, site, start, conf):
  """The deletion junctions of the classifier, placed on the consensus of
  the first arm. A junction whose two sides lie on either side of the
  site comes from a genome that has lost the site."""
  classifier = os.path.join(sample["processed_dir"], "classifier")
  summary = os.path.join(classifier, "classifier_summary.json")
  panel = os.path.join(classifier, "references.fasta")
  if start is None or not os.path.exists(summary) \
     or not os.path.exists(panel):
    return []
  found = jc.load(summary, panel, lambda n: run.plain(site.segment)
                  if n == site.segment else None,
                  int(conf["junctions"]["min_reads"])).get(site.segment, [])
  rows = []
  for a, b, reads in sorted(found, key=lambda x: -x[2]):
    rows.append({
        "sample_id": sid, "from": a if a is not None else "",
        "to": b if b is not None else "",
        "from_offset": a - start if a is not None else "",
        "to_offset": b - start if b is not None else "", "reads": reads,
        "over_site": bool(a is not None and b is not None
                          and a < start <= b)})
  return rows


def main():
  sid = sys.argv[1]
  ds = run_files.dataset()
  conf = run_files.settings()
  site = run_files.site(conf)
  sample = run_files.sample_of(ds, sid)
  motifs, sites = [], []
  first_run, first_start = None, None
  for arm, column, _ in run_files.arms(conf):
    path = sample.get(column, "")
    if not path or not os.path.isdir(path):
      continue
    run = IrmaRun(path)
    rows, start = motif_rows(sid, arm, run, site)
    motifs += rows
    sites += site_rows(sid, arm, run, site, start,
                       int(conf["irma"]["window"]))
    if first_run is None:
      first_run, first_start = run, start
  write_tsv(run_files.by_sample(sid, "consensus_motifs.tsv"), motifs,
            MOTIF_COLUMNS)
  write_tsv(run_files.by_sample(sid, "irma_site.tsv"), sites, SITE_COLUMNS)
  junc = [] if first_run is None else junction_rows(
      sid, sample, first_run, site, first_start, conf,
      ds.get("resources.classifier_reference_panel"))
  write_tsv(run_files.by_sample(sid, "deletion_junctions.tsv"), junc,
            JUNCTION_COLUMNS)


if __name__ == "__main__":
  main()
