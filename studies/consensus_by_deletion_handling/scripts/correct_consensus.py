#!/usr/bin/env python3
"""Arm E: the consensus of arm C corrected by read class, for one sample
(read_class_correction.py has the rule), in two variants: judged against
the full templates (E), and against all reads that are not DI reads
(E-all).

Usage:
  correct_consensus.py <sample_id>
After arm C.

Reads the IRMA run of arm C (its plain and amended consensus and its BAM
of each segment) and the class of each read from flucut's output of arm
C, and writes, in irma_E/ and irma_E-all/ of the sample (layout.py):
  amended_consensus/<name>_<n>.fa   the corrected consensus of segment n
  A_<gene>*.fasta                   the same, under C's IRMA name, so that
                                    the readers of IRMA runs read arm E
  corrections.tsv                   one line per column changed or flagged
  segments.tsv                      per segment: the DI region, its columns,
                                    those changed and flagged, and those
                                    with fewer than MIN_OTHER other reads
"""

import csv
import glob
import os
import shutil
import sys

import pysam

import read_class_correction as rcc  # noqa: E402
from layout import corrected_dir, flucut_dir, irma_dir  # noqa: E402
from compare import _amended_at  # noqa: E402
from irma_before_after.irma_output import GENES, IrmaRun  # noqa: E402

SEGMENT_FIELDS = ["gene", "name", "length", "region_end_left",
                  "region_start_right", "columns_in_region",
                  "fewer_reference_reads", "changed", "flagged",
                  "insertions_changed", "n_c", "n_corrected"]
COLUMN_FIELDS = ["gene", "column", "plain", "call_c", "call_corrected",
                 "majority_di", "majority_reference", "di", "reference",
                 "alleles_di", "alleles_reference", "decision"]
VARIANTS = {"full": ("full",), "all": ("full", "rest")}


def write_fasta(path, name, seq):
  with open(path, "w") as f:
    f.write(f">{name}\n")
    for k in range(0, len(seq), 70):
      f.write(seq[k:k + 70] + "\n")


def correct_segment(run, n, classes, outs):
  """Correct segment n in each variant; outs: variant -> (folder, stem).
  Returns variant -> (segment line, column lines)."""
  name = run.segment_name(n)
  plain, amended = (run.plain(n), run.amended(n)) if name else (None, None)
  bam_path = f"{run.path}/{name}.bam"
  if plain is None or amended is None or not os.path.exists(bam_path):
    return {}
  bam = pysam.AlignmentFile(bam_path)
  counts, left, right = rcc.count(bam, bam.references[0], len(plain),
                                  classes)
  region = rcc.junction_region(left, right, len(plain))
  inside = ([i for i in range(len(plain))
             if i <= region[0] or i >= region[1]] if region else [])
  am = _amended_at(plain, amended)
  gene = GENES[n]
  result = {}
  for variant, parts in VARIANTS.items():
    reference = counts[parts[0]]
    for p in parts[1:]:
      reference = reference + counts[p]
    chars, rows = rcc.correct(plain, am, counts["di"], reference, region)
    seq = "".join(chars).replace("-", "")
    out, stem = outs[variant]
    write_fasta(f"{out}/amended_consensus/{stem}_{n}.fa", f"{stem}_{n}",
                seq)
    write_fasta(f"{out}/{name}.fasta", name, seq)
    d_ref = reference.depth()
    seg = {"gene": gene, "name": name, "length": len(plain),
           "region_end_left": region[0] + 1 if region else "",
           "region_start_right": region[1] + 1 if region else "",
           "columns_in_region": len(inside),
           "fewer_reference_reads": sum(d_ref[i] < rcc.MIN_REFERENCE
                                        for i in inside),
           "changed": sum(r["decision"] == "changed" for r in rows),
           "flagged": sum(r["decision"].startswith("flagged")
                          for r in rows),
           "insertions_changed": sum(r["decision"] == "insertion changed"
                                     for r in rows),
           "n_c": amended.count("N"), "n_corrected": seq.count("N")}
    result[variant] = (seg, [{"gene": gene, **r} for r in rows])
  return result


def correct_run(irma_path, reads_path, outs):
  """Correct every segment of the IRMA run of cut reads irma_path, the
  classes of the reads read from flucut's output reads_path; outs:
  variant -> output folder. Returns variant -> segment lines."""
  run = IrmaRun(irma_path)
  classes = rcc.read_classes(reads_path)
  parts = {}
  for v, out in outs.items():
    part = out + ".part"
    shutil.rmtree(part, ignore_errors=True)
    os.makedirs(f"{part}/amended_consensus")
    parts[v] = (part, os.path.basename(out))
  segs = {v: [] for v in outs}
  cols = {v: [] for v in outs}
  for n in sorted(GENES):
    for v, (seg, rows) in correct_segment(run, n, classes, parts).items():
      segs[v].append(seg)
      cols[v] += rows
  for v, out in outs.items():
    part = parts[v][0]
    for path, fields, rows in (
            (f"{part}/segments.tsv", SEGMENT_FIELDS, segs[v]),
            (f"{part}/corrections.tsv", COLUMN_FIELDS, cols[v])):
      with open(path, "w", newline="") as f:
        w = csv.DictWriter(f, fields, delimiter="\t",
                           lineterminator="\n")
        w.writeheader()
        w.writerows(rows)
    shutil.rmtree(out, ignore_errors=True)
    os.rename(part, out)
  return segs


def main():
  if len(sys.argv) != 2:
    sys.exit(__doc__)
  sid = sys.argv[1]
  outs = {v: corrected_dir(sid, v) for v in VARIANTS}
  irma = irma_dir("c", sid)
  reads = sorted(glob.glob(f"{flucut_dir('cut', sid)}/*.fastq.gz"))
  if not os.path.isdir(irma) or len(reads) != 1:
    sys.exit(f"{sid}: arm C has not run")
  segs = correct_run(irma, reads[0], outs)
  for v, seg in segs.items():
    print(f"{sid} ({v}): {sum(s['changed'] for s in seg)} columns "
          f"changed, {sum(s['flagged'] for s in seg)} flagged")


if __name__ == "__main__":
  main()
