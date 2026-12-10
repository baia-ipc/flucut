#!/usr/bin/env python3
"""The consensus changes recounted without the primer-proximal deletion
reads, and the alleles of each read class at the changed positions.

The changes are those of one pair (--pair) of the table --changes: the
positions where the consensus of all reads (A: IRMA on the trimmed
reads with the deletion reads left whole,
irma_uncut_dir) differs from that of the 5' terminal reads only (B:
irma_full_templates_dir). For each position, the reads of A are taken
from its IRMA alignment, at the position in A's consensus; each read is
put in its flucut class (the class files of flucut_classes_dir), and
each deletion read is given the junctions the mapping check found in it
(--junctions: the by_sample directory of deletion_junction_features). A
deletion read is primer-proximal if one of its junctions has a
breakpoint within the distance of an internal priming site of its sample
or of a terminal primer, at each of --proximal-distances; a deletion
read in which the mapping check found no junction is kept.

Recount. A, C, G, T and deletions are counted over all reads (the recount
of A), and again without the primer-proximal deletion reads (A'); each is
called with IRMA's rules for the amended consensus (irma_calls.py). Which
minority alleles may give an ambiguity code is taken from IRMA itself: the
alleles it called as variants at the position in A or in B
(`tables/<segment>-variants.txt`), since its variant caller applies
filters beyond the frequency. The change survives if A' still gets A's
call, and is undone if A' gets the call of the 5' terminal reads; indels are
not recounted. This is a recount of IRMA's own alignment, not a new
assembly: the reads that remain are not realigned.

Read classes. At each position, the alleles of the 5' terminal reads (IRMA
alignment of B, at the position in B's consensus) against those of the
deletion reads; and for pairs of changed positions of a segment at most
500 bases apart, the two-position haplotypes of each class.

Writes into --out: consensus_recount.tsv (one row per position) and
haplotype_pairs.tsv; recount_summary.py summarises them.
"""
import argparse
import glob
import gzip
import os
import re
import sys
from collections import Counter, defaultdict
from multiprocessing import Pool

import numpy as np
import pandas as pd
import pysam
from predictions_eval.flucut_names import CT_DELETION

from irma_calls import amended_call, majority, share_of
from studylib.tables import read_frame
from studylib.dataset import Dataset

PAIR_SPAN = 500
ARGS = None


def raw_id(name: str) -> str:
  """The read of a flucut part (`<read>_<n>`)."""
  return re.sub(r"_\d+$", "", name)


def pileup_bases(bam_path: str, contig: str, positions: list[int]
                 ) -> dict[int, dict[str, str]]:
  """For each 1-based position, the base of each read there ('-' for a
  deletion); a read aligned twice counts once, primary first."""
  out = {}
  with pysam.AlignmentFile(bam_path) as bam:
    for pos in positions:
      reads: dict[str, str] = {}
      secondary: dict[str, str] = {}
      for col in bam.pileup(contig, pos - 1, pos, truncate=True,
                            stepper="nofilter", min_base_quality=0,
                            ignore_orphans=False, max_depth=10**8):
        for pr in col.pileups:
          if pr.is_refskip:
            continue
          aln = pr.alignment
          b = "-" if pr.is_del else \
              aln.query_sequence[pr.query_position].upper()
          target = secondary if (aln.is_secondary or
                                 aln.is_supplementary) else reads
          target.setdefault(aln.query_name, b)
      for k, v in secondary.items():
        reads.setdefault(k, v)
      out[pos] = reads
  return out


def deletion_names(classes_dir: str, wanted: set[str]) -> set[str]:
  """Reads of the flucut deletion class among `wanted`."""
  paths = glob.glob(os.path.join(classes_dir, f"*.{CT_DELETION}.fastq.gz"))
  if len(paths) != 1:
    raise SystemExit(f"{classes_dir}: expected one deletion class file")
  out = set()
  with gzip.open(paths[0], "rt") as f:
    for i, line in enumerate(f):
      if i % 4 == 0:
        name = line[1:].split(None, 1)[0]
        if name in wanted:
          out.add(name)
  return out


def proximal_junctions(junctions: str, sample: str, distances: list[int]
                       ) -> dict[int, set[int]]:
  j = read_frame(os.path.join(junctions, "junctions", sample + ".tsv.gz"))
  site = np.minimum(j["left_site_distance"].replace(-1, 10**9),
                    j["right_site_distance"].replace(-1, 10**9))
  term = np.minimum(j["left_terminus_distance"],
                    j["right_terminus_distance"])
  return {d: set(j.loc[(site <= d) | (term <= d), "junction"])
          for d in distances}


def read_junctions(junctions: str, sample: str, raws: set[str]
                   ) -> dict[str, list[int]]:
  out: dict[str, list[int]] = defaultdict(list)
  path = os.path.join(junctions, "read_junctions", sample + ".tsv.gz")
  for chunk in read_frame(path, chunksize=2_000_000):
    chunk = chunk[chunk["read"].isin(raws)]
    for r, jid in zip(chunk["read"], chunk["junction"]):
      out[r].append(int(jid))
  return out


def b_bam(irma_full: str, irma_name: str) -> str | None:
  """IRMA alignment of the same segment in the assembly of the 5' terminal
  reads."""
  if not irma_full or not os.path.isdir(irma_full):
    return None
  exact = os.path.join(irma_full, irma_name + ".bam")
  if os.path.exists(exact):
    return exact
  prefix = "_".join(irma_name.split("_")[:2])
  found = sorted(glob.glob(os.path.join(irma_full, prefix + "*.bam")))
  return found[0] if found else None


def called_variants(bam_path: str | None) -> dict[int, set[str]]:
  """Minority alleles IRMA called at each position of a segment, from
  the variants table beside its alignment."""
  out: dict[int, set[str]] = defaultdict(set)
  if bam_path is None:
    return out
  seg = os.path.basename(bam_path)[:-len(".bam")]
  path = os.path.join(os.path.dirname(bam_path), "tables",
                      seg + "-variants.txt")
  if os.path.exists(path):
    v = read_frame(path)
    for pos, allele in zip(v["Position"], v["Minority_Allele"]):
      out[int(pos)].add(str(allele))
  return out


def contig_of(bam_path: str) -> str:
  with pysam.AlignmentFile(bam_path) as bam:
    return bam.references[0]


def process(task: tuple[dict, pd.DataFrame]) -> tuple[list, list]:
  row, changes = task
  a = ARGS
  sample = row["sample_id"]
  dists = a.distances
  a_bases, b_bases, a_var, b_var = {}, {}, {}, {}
  for irma_name, g in changes.groupby("irma_name"):
    path = os.path.join(row["irma_uncut_dir"], irma_name + ".bam")
    a_bases[irma_name] = pileup_bases(
        path, contig_of(path),
        sorted(set(p for p in g["pos_before"] if p > 0)))
    bp = b_bam(row["irma_full_templates_dir"], irma_name)
    a_var[irma_name] = called_variants(path)
    b_var[irma_name] = called_variants(bp)
    if bp is not None:
      b_bases[irma_name] = pileup_bases(
          bp, contig_of(bp),
          sorted(set(p for p in g["pos_after"] if p > 0)))
  names = {n for per in a_bases.values() for reads in per.values()
           for n in reads}
  dels = deletion_names(row["flucut_classes_dir"], names)
  rj = read_junctions(a.junctions, sample, {raw_id(n) for n in dels})
  prox_j = proximal_junctions(a.junctions, sample, dists)

  def status(name: str, d: int) -> str:
    if name not in dels:
      return "other class"
    js = rj.get(raw_id(name))
    if not js:
      return "no junction"
    return "proximal" if any(x in prox_j[d] for x in js) else "distal"

  out_rows, pair_rows = [], []
  for r in changes.itertuples():
    reads = a_bases[r.irma_name].get(r.pos_before, {})
    full = b_bases.get(r.irma_name, {}).get(r.pos_after, {}) \
        if r.pos_after > 0 else {}
    all_c = Counter(reads.values())
    callable_ = a_var[r.irma_name].get(r.pos_before, set()) | \
        b_var[r.irma_name].get(r.pos_after, set())
    rec = {"sample_id": sample, "segment": r.segment, "gene": r.gene,
           "irma_name": r.irma_name, "class": r.change_class, "kind": r.kind,
           "pos_before": r.pos_before, "pos_after": r.pos_after,
           "before": r.before, "after": r.after,
           "depth_recount": sum(all_c[b] for b in "ACGT-"),
           "called_variants": "".join(sorted(callable_)),
           "call_recount": amended_call(all_c, a.min_support, a.min_ambig,
                                        callable_)}
    st_main = {n: status(n, a.proximal_distance) for n in reads}
    rec["deletion_reads"] = sum(s != "other class" for s in st_main.values())
    rec["deletion_reads_no_junction"] = sum(s == "no junction"
                                            for s in st_main.values())
    for d in dists:
      st = st_main if d == a.proximal_distance else \
          {n: status(n, d) for n in reads}
      kept = Counter(b for n, b in reads.items() if st[n] != "proximal")
      rec[f"proximal_deletion_reads_{d}"] = sum(
          s == "proximal" for s in st.values())
      call = amended_call(kept, a.min_support, a.min_ambig, callable_)
      rec[f"call_without_proximal_{d}"] = call
      if r.kind == "indel":
        outcome = "indel, not recounted"
      elif rec["call_recount"] != r.before:
        outcome = "recount differs from A"
      elif call == r.before:
        outcome = "survives"
      elif call == r.after:
        outcome = "undone"
      else:
        outcome = "other call"
      rec[f"outcome_{d}"] = outcome
    # alleles by read class
    full_c = Counter(full.values())
    dist_c = Counter(b for n, b in reads.items() if st_main[n] == "distal")
    prox_c = Counter(b for n, b in reads.items()
                     if st_main[n] == "proximal")
    delc = dist_c + prox_c + Counter(
        b for n, b in reads.items() if st_main[n] == "no junction")
    for label, c in (("full", full_c), ("deletion", delc),
                     ("deletion_distal", dist_c),
                     ("deletion_proximal", prox_c)):
      m, sh, tot = majority(c)
      rec[f"{label}_reads"] = tot
      rec[f"{label}_majority"] = m
      rec[f"{label}_majority_share"] = round(sh, 4)
      rec[f"{label}_share_of_before"] = round(share_of(c, r.before), 4) \
          if r.before not in "-N" else float("nan")
    out_rows.append(rec)

  # two-position haplotypes
  for (irma_name,), g in changes.groupby(["irma_name"]):
    g = g.sort_values("pos_before")
    recs = list(g.itertuples())
    for i in range(len(recs)):
      for k in range(i + 1, len(recs)):
        p, q = recs[i], recs[k]
        if q.pos_before - p.pos_before > PAIR_SPAN:
          break
        ap = a_bases[irma_name]
        da, db = ap.get(p.pos_before, {}), ap.get(q.pos_before, {})
        hap = defaultdict(Counter)
        for n in sorted(set(da) & set(db)):
          s = status(n, a.proximal_distance)
          if s == "other class":
            continue
          h = da[n] + db[n]
          hap["deletion"][h] += 1
          hap["deletion_" + ("proximal" if s == "proximal"
                             else "distal")][h] += 1
        bb = b_bases.get(irma_name, {})
        fa, fb = bb.get(p.pos_after, {}), bb.get(q.pos_after, {})
        for n in sorted(set(fa) & set(fb)):
          hap["full"][fa[n] + fb[n]] += 1
        pr = {"sample_id": sample, "gene": p.gene,
              "pos_before_1": p.pos_before,
              "pos_before_2": q.pos_before,
              "class_1": p.change_class, "class_2": q.change_class}
        full_top = top_haplotype(hap["full"])[0]
        for label in ("full", "deletion", "deletion_distal",
                      "deletion_proximal"):
          c = hap[label]
          tot = sum(c.values())
          top, n_top = top_haplotype(c)
          pr[f"{label}_reads"] = tot
          pr[f"{label}_top"] = top
          pr[f"{label}_top_share"] = round(n_top / tot, 4) \
              if tot else float("nan")
          pr[f"{label}_share_of_full_top"] = round(
              c[full_top] / tot, 4) if tot and full_top else \
              float("nan")
        pair_rows.append(pr)
  return out_rows, pair_rows


def top_haplotype(c: Counter) -> tuple[str, int]:
  """Most frequent haplotype and its count; on a tie, the first in
  alphabetical order, so that the result does not depend on the order
  the reads were seen."""
  if not c:
    return "", 0
  return min(c.items(), key=lambda kv: (-kv[1], kv[0]))


def init(args):
  global ARGS
  ARGS = args


def samples_of_dataset() -> list[dict]:
  """The samples of the dataset file of the environment variable DATASET
  (sorted by sample), with the columns the recount reads."""
  ds = Dataset(os.environ["DATASET"])
  return [{"sample_id": r["sample"],
           "irma_uncut_dir": r["irma_uncut_dir"],
           "irma_full_templates_dir": r["irma_full_templates_dir"],
           "flucut_classes_dir": r["flucut_classes_dir"]}
          for r in ds.samples]


def main() -> None:
  p = argparse.ArgumentParser(description=__doc__,
                              formatter_class=argparse.RawTextHelpFormatter)
  p.add_argument("--changes", required=True)
  p.add_argument("--pair", required=True,
                 help="the pair of --changes: all reads against the full "
                      "templates")
  p.add_argument("--junctions", required=True)
  p.add_argument("--proximal-distances", default="10,20,50")
  p.add_argument("--proximal-distance", type=int, default=20)
  p.add_argument("--min-support", type=int, default=50)
  p.add_argument("--min-ambig", type=float, default=0.20)
  p.add_argument("--jobs", type=int, default=4)
  p.add_argument("--out", required=True)
  a = p.parse_args()
  a.distances = sorted({int(x) for x in a.proximal_distances.split(",")}
                       | {a.proximal_distance})
  samples = samples_of_dataset()
  ch = read_frame(a.changes)
  ch = ch[ch["pair"] == a.pair].copy() \
      .rename(columns={"class": "change_class"})
  if not len(ch):
    sys.exit(f"{a.changes} has no rows of the pair '{a.pair}': run the "
             "whole-genome comparison of that pair (all reads against the "
             "5' terminal reads only) first")
  for c in ("pos_before", "pos_after"):
    ch[c] = pd.to_numeric(ch[c], errors="coerce").fillna(0).astype(int)
  print(f"{len(ch)} changed positions in {ch['sample_id'].nunique()} "
        "samples")
  tasks = [(row, ch[ch["sample_id"] == row["sample_id"]])
           for row in samples
           if (ch["sample_id"] == row["sample_id"]).any()]
  pos_rows, pair_rows = [], []
  with Pool(a.jobs, initializer=init, initargs=(a,)) as pool:
    for (pr, hr), (row, _) in zip(pool.imap(process, tasks), tasks):
      pos_rows += pr
      pair_rows += hr
      print(f"{row['sample_id']}: {len(pr)} positions, {len(hr)} pairs",
            flush=True)
  pos = pd.DataFrame(pos_rows).sort_values(
      ["sample_id", "segment", "pos_before"])
  pairs = pd.DataFrame(pair_rows)
  if len(pairs):
    pairs = pairs.sort_values(["sample_id", "gene", "pos_before_1",
                               "pos_before_2"])
  pos.to_csv(os.path.join(a.out, "consensus_recount.tsv"), sep="\t",
             index=False)
  pairs.to_csv(os.path.join(a.out, "haplotype_pairs.tsv"), sep="\t",
               index=False)


if __name__ == "__main__":
  main()
