#!/usr/bin/env python3
# (c) 2026 Giorgio Gonnella
"""What happens, in the IRMA run of the cut reads, to the reads that gave a
position its base in the IRMA run of the raw reads.

  part_depth.py --samples <irma_runs.tsv> --positions <error_positions.tsv>
      --arm <arm> --out <part_depth.tsv> [--jobs 4]

For each position that the cut reads turn into N (kind support_lost, not at
a junction), every read of the BAM of the raw run that has the base of the
raw consensus there (any of its bases, where the consensus has an ambiguity
code) is followed to the part of it that the cut reads contain (flucut
writes the parts of a read cut at its deletions as <read>_j1, <read>_j2,
...; the part is found by sequence). The read counts as

  short_part   its part is shorter than the minimum read length of IRMA
               (MIN_LEN of the run_info.txt of the raw run): IRMA drops it
  clipped      its part is in the BAM of the cut run, and the base is in a
               soft-clipped stretch of the alignment
  kept         its part is in the BAM of the cut run, the base aligned at
               the column of the consensus that the position has there
  elsewhere    its part is in the BAM of the cut run, the base aligned at
               another column (the aligner placed the read on the other
               side of a junction)
  removed      no part of the cut reads contains the base: flucut removed
               it from the end of the read (or wrote no part of the read)
  unplaced     its part is not in the BAM of the cut run, or the base
               cannot be found in the record of the part

Writes a row for each position: sample, segment, gene, position, raw (the
reads with the base of the raw consensus there), the five counts above, and
floor (MIN_CONS_SUPPORT of the raw run: a position with fewer agreeing reads
is masked with N).
"""

import argparse
import csv
import glob
import gzip
import os
import sys
from collections import Counter, defaultdict
from multiprocessing import Pool

import pysam

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path[:0] = [os.path.join(HERE, "..", "..", "..", "eval-tools",
                             "amplicon-classifier")]
from amplicon_classifier.irma_config import read_parameters  # noqa: E402
sys.path[:0] = [os.path.join(HERE, "..", "..", "..", "eval-tools",
                             "sample-runner")]
from sample_runner import consensus_pairs as cp  # noqa: E402

WINDOW = 7  # bases on each side of a base, to find it in the record of its part
COLUMNS = ["sample_id", "segment", "gene", "position", "raw", "short_part",
           "clipped", "kept", "elsewhere", "removed", "unplaced", "floor"]
_COMPLEMENT = str.maketrans("ACGTN", "TGCAN")
_BASES = {"A": "A", "C": "C", "G": "G", "T": "T", "R": "AG", "Y": "CT",
          "S": "CG", "W": "AT", "K": "GT", "M": "AC", "B": "CGT",
          "D": "AGT", "H": "ACT", "V": "ACG"}


def revcomp(s):
  return s.translate(_COMPLEMENT)[::-1]


def segment_bam(run_dir, gene):
  found = glob.glob(os.path.join(run_dir, f"?_{gene}.bam")) + glob.glob(
      os.path.join(run_dir, f"?_{gene}_*.bam"))
  return found[0] if found else None


def cut_reads_dir(arm_run_dir):
  """The reads flucut wrote for the arm, from the IRMA directory of the
  arm (.../IRMA/flucut-<arm>/<set>/<run>/<barcode>)."""
  prefix, rest = arm_run_dir.split("/IRMA/", 1)
  arm, tail = rest.split("/", 1)
  return os.path.join(prefix, arm, "raw", tail)


def raw_reads_at(bam, positions):
  """{read: [(position, sequence, query position, strand)]} of the reads
  with a base at the positions."""
  out = defaultdict(list)
  for p in positions:
    for col in bam.pileup(bam.references[0], p - 1, p, truncate=True,
                          stepper="nofilter", min_base_quality=0,
                          max_depth=10 ** 7):
      for pr in col.pileups:
        if not (pr.is_del or pr.is_refskip):
          a = pr.alignment
          out[a.query_name].append((p, a.query_sequence, pr.query_position))
  return out


def cut_parts(fastq, wanted):
  """{read: {part name: sequence}} of the reads in wanted."""
  parts = defaultdict(dict)
  with gzip.open(fastq, "rt") as handle:
    name = None
    for i, line in enumerate(handle):
      if i % 4 == 0:
        name = line[1:].split()[0]
      elif i % 4 == 1:
        read = name.split("_j")[0] if "_j" in name else name
        if read in wanted:
          parts[read][name] = line.strip()
  return parts


def find_part(seq, q, parts):
  """(part name, its length, first and last place of the part in seq) of the
  part of a read that contains its base q, or None."""
  for name, part in parts.items():
    i = seq.find(part[:20])
    forward = i >= 0
    if not forward:
      i = seq.find(revcomp(part)[:20])
    if i >= 0 and i <= q < i + len(part):
      return name, len(part), i, i + len(part)
  return None


def base_column(record, seq, q, lo, hi):
  """(whether the base q of seq, found in the part's record, is aligned,
  its 1-based column of the reference): None if it cannot be found there;
  the part is seq[lo:hi], and the bases around q that are looked for stay
  inside it."""
  start = max(lo, q - WINDOW)
  km = seq[start:min(hi, q + WINDOW + 1)]
  if len(km) < 8:
    return None
  j = record.query_sequence.find(km)
  offset = q - start
  if j < 0:
    j = record.query_sequence.find(revcomp(km))
    offset = len(km) - 1 - offset
  if j < 0:
    return None
  i = j + offset
  if not record.query_alignment_start <= i < record.query_alignment_end:
    return False, None
  ref = dict(record.get_aligned_pairs()).get(i)
  return True, None if ref is None else ref + 1


def sample_rows(job):
  run, arm, rows = job
  sample, raw_dir = run[0], run[1]
  arm_dir = run[2].replace("flucut-default", "flucut-" + arm)
  info = read_parameters(os.path.join(raw_dir, "logs", "run_info.txt"))
  min_len, floor = info["MIN_LEN"], info.get("MIN_CONS_SUPPORT", "")
  fastq = glob.glob(os.path.join(cut_reads_dir(arm_dir), "*.fastq.gz"))[0]
  by_gene = defaultdict(list)
  for r in rows:
    by_gene[(r["gene"], r["segment"])].append(int(r["position"]))
  at, bams = {}, {}
  for (gene, segment), positions in by_gene.items():
    run = cp.IrmaRun(raw_dir)
    called = cp.amended_at(run.plain(int(segment)), run.amended(int(segment)))
    bams[gene] = (pysam.AlignmentFile(segment_bam(raw_dir, gene)),
                  {r.query_name: r for r in pysam.AlignmentFile(
                      segment_bam(arm_dir, gene))})
    for read, lst in raw_reads_at(bams[gene][0], positions).items():
      at.setdefault(read, []).extend(
          (gene, segment, *x) for x in lst
          if x[1][x[2]].upper() in _BASES.get(called.get(x[0], "N"), ""))
  columns = {}  # {(gene, segment): column of the raw consensus -> of the arm's}
  for gene, segment in by_gene:
    a, b = cp.IrmaRun(raw_dir), cp.IrmaRun(arm_dir)
    n = int(segment)
    columns[(gene, segment)] = {
        i: j for i, j, _, _ in cp.columns(a.plain(n), b.plain(n))
        if i and j}
  parts = cut_parts(fastq, set(at))
  counts = defaultdict(Counter)
  for read, lst in at.items():
    for gene, segment, p, seq, q in lst:
      c = counts[(gene, segment, p)]
      c["raw"] += 1
      found = find_part(seq, q, parts.get(read, {}))
      if found is None:
        c["removed"] += 1
        continue
      name, length, lo, hi = found
      record = bams[gene][1].get(name)
      if length < min_len:
        c["short_part"] += 1
      elif record is None:
        c["unplaced"] += 1
      else:
        found_base = base_column(record, seq, q, lo, hi)
        if found_base is None:
          c["unplaced"] += 1
        elif not found_base[0]:
          c["clipped"] += 1
        elif found_base[1] == columns[(gene, segment)].get(p):
          c["kept"] += 1
        else:
          c["elsewhere"] += 1
  return [[sample, segment, gene, p, c["raw"], c["short_part"],
           c["clipped"], c["kept"], c["elsewhere"], c["removed"], c["unplaced"],
           floor]
          for (gene, segment, p), c in sorted(counts.items())]


def main():
  ap = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
  ap.add_argument("--samples", required=True)
  ap.add_argument("--positions", required=True)
  ap.add_argument("--arm", required=True)
  ap.add_argument("--out", required=True)
  ap.add_argument("--jobs", type=int, default=1)
  args = ap.parse_args()
  runs = {r[0]: r for r in csv.reader(open(args.samples), delimiter="\t")}
  wanted = defaultdict(list)
  for r in csv.DictReader(open(args.positions), delimiter="\t"):
    if r["error"] == "not at a junction" and r["kind"] == "support_lost" \
        and r["sample_id"] in runs:
      wanted[r["sample_id"]].append(r)
  jobs = [(runs[s], args.arm, rows) for s, rows in sorted(wanted.items())]
  with open(args.out, "w", newline="") as out, Pool(args.jobs) as pool:
    writer = csv.writer(out, delimiter="\t")
    writer.writerow(COLUMNS)
    for k, rows in enumerate(pool.imap(sample_rows, jobs)):
      writer.writerows(rows)
      print(f"{k + 1}/{len(jobs)} {jobs[k][0][0]}", file=sys.stderr,
            flush=True)


if __name__ == "__main__":
  main()
