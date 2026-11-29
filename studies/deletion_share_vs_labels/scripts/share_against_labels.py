"""Reads with an internal deletion in each sample: the share flucut
reports per segment (both read files), against the labels of the same
sample and segment (a curators' flag, a deletion caller's breakpoints).

Usage: python share_against_labels.py <samples.tsv> <labels.tsv> <tables dir>
Input: <samples.tsv>: the columns sample and label (the name of the
sample in the labels); <labels.tsv>: one row per labelled sample and
segment, with the columns sample, segment, manual_defective,
dipscan_breakpoints, dipscan_delvg_share and dipscan_deletions;
<tables dir>/flucut_segments.tsv (studylib.flucut_tables).
Output: <tables dir>/deletion_reads.tsv, one row per sample and segment
(the column run names the sample).
"""
import csv
import os
import sys

GENE = {"MP": "M"}


def main(samples_tsv, labels_tsv, tables_dir):
  samples = list(csv.DictReader(open(samples_tsv), delimiter="\t"))
  labels = {}
  for r in csv.DictReader(open(labels_tsv), delimiter="\t"):
    labels[(r["sample"], GENE.get(r["segment"], r["segment"]))] = r
  shares = {}
  for r in csv.DictReader(open(os.path.join(tables_dir,
                                            "flucut_segments.tsv")),
                          delimiter="\t"):
    shares.setdefault((r["run"], r["gene"]), []).append(
      (r["file"], r["deletion_share"], r["mean_depth"]))
  out = csv.writer(open(os.path.join(tables_dir, "deletion_reads.tsv"),
                        "w"), delimiter="\t", lineterminator="\n")
  out.writerow(["run", "sample", "gene", "flucut_deletion_share_r1",
                "flucut_deletion_share_r2", "mean_depth_r1",
                "curators_flag", "dipscan_breakpoints",
                "dipscan_delvg_share", "dipscan_deletions"])
  for s in sorted(samples, key=lambda s: s["sample"]):
    genes = sorted({g for (r, g) in shares if r == s["sample"]})
    for gene in genes:
      v = sorted(shares[(s["sample"], gene)])
      lab = labels.get((s["label"], gene), {})
      out.writerow([s["sample"], s["label"], gene, v[0][1],
                    v[1][1] if len(v) > 1 else "NA", v[0][2],
                    lab.get("manual_defective", "NA"),
                    lab.get("dipscan_breakpoints", "NA"),
                    lab.get("dipscan_delvg_share", "") or "NA",
                    lab.get("dipscan_deletions", "") or "NA"])


if __name__ == "__main__":
  if len(sys.argv) != 4:
    sys.exit(__doc__)
  main(*sys.argv[1:])
