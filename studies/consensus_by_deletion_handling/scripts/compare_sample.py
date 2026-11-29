#!/usr/bin/env python3
"""Compare the consensus of arm A and of another arm (B, C or D, see
layout.py) of one sample, position by position, and attribute each
difference.

Usage:
  compare_sample.py <arm> <sample_id> [<references.fasta>]
After the arm has run and after the left-out reads have been mapped
(run.sh, steps assemble and left_out). <references.fasta> is the
reference panel flucut-posthoc mapped the reads of arm A to, in whose
coordinates the junctions of the sample's posthoc_summary.json are given
(without it, or without a posthoc summary, no junction is known).

The reads of the classes the arm leaves out, mapped to the consensus of
A, tell which bases they carried: all three classes for B, the deletion
reads for D. Arm C leaves no read out: the deletion reads mapped whole
are used in the same way, and "left-out" then means the bases they
contributed in A and no longer do once they are cut.

Writes results/samples/<sample>/compare_<arm>/, with the letter of the
arm in the column names instead of b:
  differences.tsv  one line per differing column (see compare.py and
                   attribution.py for the fields)
  segments.tsv     per segment: lengths, counts by kind and by class
  depth.tsv.gz     per position of the consensus of A: depth of A, of B
                   (at the aligned position; empty where B has a gap)
                   and of the deletion reads
"""

import collections
import csv
import gzip
import os
import sys


import posthoc_junctions as junctions  # noqa: E402
import layout as arms  # noqa: E402
from irma_before_after.align import position_map  # noqa: E402
from attribution import (attribute, classify_long_indels,
                         classify_other_reference)  # noqa: E402
from compare import compare_segment, count_plain  # noqa: E402
from irma_before_after.irma_output import GENES, IrmaRun  # noqa: E402

KINDS = ["support_lost", "support_gained", "ambiguity_appeared",
         "ambiguity_gone", "ambiguity_changed", "substitution", "indel",
         "long_indel", "length", "plain_only"]
CLASSES = ["subtype", "coverage", "threshold", "breakpoint", "di_assembled",
           "majority",
           "end_extended"]


def removed_counts(path, seg_names, classes):
  """(segment, position, class) -> {A, C, G, T}, positions of arm A,
  for the given classes of reads."""
  seg_of = {name: n for n, name in seg_names.items() if name}
  out = collections.defaultdict(dict)
  with gzip.open(path, "rt") as f:
    for r in csv.DictReader(f, delimiter="\t"):
      n = seg_of.get(r["reference"])
      if n is not None and r["class"] in classes:
        out[n][(int(r["position"]), r["class"])] = {
            b: int(r[b]) for b in "ACGT"}
  return out


def write_tsv(path, rows, fields, arm):
  """Write the rows; the fields are named for the arm (layout.py)."""
  with open(path, "w", newline="") as f:
    w = csv.writer(f, delimiter="\t")
    w.writerow([arms.to_arm(k, arm) for k in fields])
    for r in rows:
      w.writerow([arms.to_arm(r[k], arm) if k == "status"
                  else r.get(k, "") for k in fields])


def main():
  if len(sys.argv) not in (3, 4) or sys.argv[1].lower() not in arms.ARMS:
    sys.exit(__doc__)
  arm, sid = sys.argv[1].lower(), sys.argv[2]
  references = sys.argv[3] if len(sys.argv) > 3 else ""
  base = arms.sample_dir(sid)
  out = arms.comparison_dir(arm, sid)
  s = arms.sample_row(sid)
  run_a = IrmaRun(s["irma_a"])
  run_b = IrmaRun(arms.irma_dir(arm, sid))
  if not os.path.isdir(run_b.path):
    sys.exit(f"{sid}: arm {arm.upper()} has not run ({run_b.path})")
  names_a = {n: run_a.segment_name(n) for n in GENES}
  removed = removed_counts(f"{base}/left_out_reads/base_counts.tsv.gz",
                           names_a, arms.ARMS[arm]["left_out"])
  junc = (junctions.load(s["posthoc"], references, run_a)
          if s["posthoc"] and references else {})
  os.makedirs(out, exist_ok=True)
  diffs, segs, depth = [], [], []
  reads_a, reads_b = run_a.read_counts(), run_b.read_counts()
  for n, gene in GENES.items():
    pa, pb = run_a.plain(n), run_b.plain(n)
    seg = {"sample_id": sid, "segment": n, "gene": gene,
           "name_a": names_a[n] or "", "name_b": run_b.segment_name(n) or "",
           "length_a": len(pa) if pa else 0,
           "length_b": len(pb) if pb else 0}
    seg["irma_reads_a"] = reads_a.get(seg["name_a"], 0)
    seg["irma_reads_b"] = reads_b.get(seg["name_b"], 0)
    am_a, am_b = run_a.amended(n), run_b.amended(n)
    seg["n_a"] = am_a.count("N") if am_a else ""
    seg["n_b"] = am_b.count("N") if am_b else ""
    if not pa or not pb:
      seg["status"] = "missing in A" if not pa else "missing in B"
      segs.append(seg)
      continue
    seg["status"] = "compared"
    rows = compare_segment(pa, am_a, pb, am_b)
    cov_a, cov_b = run_a.coverage(n), run_b.coverage(n)
    al_a, al_b = run_a.alleles(n), run_b.alleles(n)
    var_a, var_b = run_a.variants(n), run_b.variants(n)
    js = junc.get(n, [])
    for r in rows:
      r.update(sample_id=sid, segment=n, gene=gene)
      attribute(r, cov_a, cov_b, al_a, al_b, var_a, var_b,
                removed.get(n, {}), lambda p: junctions.distance(js, p))
    classify_long_indels(rows)
    classify_other_reference(rows, seg["name_a"], seg["name_b"])
    diffs += rows
    kinds = collections.Counter(r["kind"] for r in rows)
    classes = collections.Counter(r["class"] for r in rows)
    seg.update({k: kinds[k] for k in KINDS})
    seg.update({f"class_{c}": classes[c] for c in CLASSES})
    seg.update({f"plain_{k}": v for k, v in count_plain(pa, pb).items()})
    seg["junctions"] = " ".join(f"{a}-{b}:{r}" for a, b, r in js)
    segs.append(seg)
    to_b = position_map(pa, pb)
    rem = removed.get(n, {})
    for p in range(1, len(pa) + 1):
      q = to_b.get(p)
      dr = rem.get((p, "deletion"))
      depth.append((n, gene, p, cov_a.get(p, (0,))[0],
                    cov_b.get(q, (0,))[0] if q else "",
                    sum(dr.values()) if dr else 0))
  dfields = ["sample_id", "segment", "gene", "pos_a", "pos_b", "near_a",
             "near_b", "kind", "end", "indel_run", "run_start", "plain_a",
             "plain_b", "amended_a", "amended_b",
             "plain_differs", "class", "depth_a", "support_a", "depth_b",
             "support_b", "quality_b", "alleles_a", "alleles_b",
             "minority_allele", "minority_a", "minority_b", "mixed_a",
             "mixed_b",
             "crosses_min_ambig", "variant_called_a", "variant_called_b",
             "shift_p", "left_out_differs", "minority_left_out",
             "minority_deletion_reads", "majority_b", "depth_b_below_min",
             "deletion_reads",
             "internal_reads", "other_reads", "deletion_reads_allele",
             "junction_distance", "junction_reads"]
  write_tsv(f"{out}/differences.tsv", diffs, dfields, arm)
  sfields = (["sample_id", "segment", "gene", "status", "name_a", "name_b",
              "length_a", "length_b", "irma_reads_a", "irma_reads_b", "n_a",
              "n_b"] + KINDS
             + [f"class_{c}" for c in CLASSES]
             + ["plain_substitution", "plain_indel", "plain_length",
                "junctions"])
  write_tsv(f"{out}/segments.tsv", segs, sfields, arm)
  with gzip.open(f"{out}/depth.tsv.gz", "wt") as f:
    f.write(f"segment\tgene\tpos_a\tdepth_a\tdepth_{arm}\t"
            "depth_deletion_reads\n")
    for r in depth:
      f.write("\t".join(map(str, r)) + "\n")
  print(f"{sid}: arm {arm.upper()}, {len(diffs)} differing columns")


if __name__ == "__main__":
  main()
