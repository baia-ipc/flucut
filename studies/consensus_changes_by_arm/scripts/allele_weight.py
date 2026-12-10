#!/usr/bin/env python3
# (c) 2026 Giorgio Gonnella
"""Test whether the weight of the deletion reads in the depth explains the
positions that cutting changes.

  allele_weight.py --samples <irma_runs.tsv> --positions <error_positions.tsv>
      ... --out <dir> [--controls 30] [--jobs 8] [--shard i/n]

<irma_runs.tsv> (work/irma_runs.tsv): sample, IRMA run of the raw reads,
IRMA run of the default run, classifier folder of the raw reads.
<error_positions.tsv> (error_types.py), one or more; the positions of the
samples with a classifier folder are tested. At each position the bases of
the reads that cover it in the BAM of the IRMA run of the raw reads are
counted separately for the reads that amplicon-classifier calls `deletion`
and for all the others. Writes to <dir>:

  allele_weight_positions.tsv   (with --shard i/n: ...positions.<i>of<n>.tsv;
      `--merge <dir>` puts the n files together) a row for each tested
      position and for CONTROLS positions of each tested segment that no
      arm changes: the reads covering it, the share of deletion reads, the
      bases of each read set, the call of IRMA's rule from all the reads
      (`call_all`), from the reads without a deletion (`call_other`), and
      the outcome.

The call is IRMA's rule (call_from_counts): N when the commonest base has
fewer than MIN_SUPPORT reads, otherwise the code of the bases with a share
of at least MIN_AMBIG of the reads. The outcomes of a changed position:
`other reads give the cut call` (the reads without a deletion give the
call of the consensus of the cut reads and not that of the raw reads: the
change is the weight of the deletion reads), `other reads give the raw
call` (they do not), `other reads give another call`; and `near a
threshold` (a share within MARGIN of MIN_AMBIG, or a commonest base within
MARGIN_READS reads of MIN_SUPPORT) when the outcome is not already the first.
"""

import argparse
import csv
import gzip
import os
import random
import sys
from collections import Counter, defaultdict
from multiprocessing import Pool

import pysam

MIN_SUPPORT = 50
MIN_AMBIG = 0.20
MARGIN = 0.03
MARGIN_READS = 10
BASES = "ACGT"
CODES = {"A": "A", "C": "C", "G": "G", "T": "T", "AG": "R", "CT": "Y",
         "CG": "S", "AT": "W", "GT": "K", "AC": "M", "CGT": "B", "AGT": "D",
         "ACT": "H", "ACG": "V", "ACGT": "N"}
COLUMNS = ["sample_id", "segment", "gene", "group", "error", "kind",
           "class_name", "position", "before", "after", "reads_deletion",
           "reads_other", "share_deletion", "bases_deletion", "bases_other",
           "call_all", "call_other", "outcome"]


def call_from_counts(counts):
  """IRMA's amended call from the counts of A, C, G, T (and '-')."""
  total = sum(counts.get(b, 0) for b in BASES + "-")
  top = max((counts.get(b, 0) for b in BASES), default=0)
  if total == 0 or top < MIN_SUPPORT:
    return "N"
  kept = "".join(b for b in BASES if counts.get(b, 0) / total >= MIN_AMBIG)
  return CODES.get(kept or max(BASES, key=lambda b: counts.get(b, 0)), "N")


def near_threshold(counts):
  """Whether the counts lie close to a rule of the call."""
  total = sum(counts.get(b, 0) for b in BASES + "-")
  if total == 0:
    return False
  top = max(counts.get(b, 0) for b in BASES)
  return abs(top - MIN_SUPPORT) <= MARGIN_READS or any(
      abs(counts.get(b, 0) / total - MIN_AMBIG) <= MARGIN for b in BASES)


def outcome(call_other, before, after, counts_all):
  if call_other == after and call_other != before:
    return "other reads give the cut call"
  if near_threshold(counts_all):
    return "near a threshold"
  return ("other reads give the raw call" if call_other == before
          else "other reads give another call")


def pileup_bases(bam, segment_name, position):
  """{read name: base or '-'} at a 1-based position."""
  out = {}
  for column in bam.pileup(segment_name, position - 1, position,
                           truncate=True, stepper="nofilter",
                           min_base_quality=0, max_depth=10 ** 7):
    for p in column.pileups:
      if p.is_refskip:
        continue
      out[p.alignment.query_name] = "-" if p.is_del else \
          p.alignment.query_sequence[p.query_position]
  return out


def categories(path, names):
  """{read name: category} of the reads in <names>, from the table of the
  classifier."""
  out = {}
  with gzip.open(path, "rt") as handle:
    head = handle.readline().rstrip("\n").split("\t")
    i, j = head.index("read"), head.index("category")
    for line in handle:
      f = line.split("\t", j + 1)
      if f[i] in names:
        out[f[i]] = f[j]
  return out


def row_of(bases, cats):
  """Counts of the bases of the deletion reads and of the others."""
  deletion, other = Counter(), Counter()
  for name, b in bases.items():
    c = cats.get(name)
    if c is None:
      continue
    (deletion if c == "deletion" else other)[b] += 1
  return deletion, other


def text(counts):
  return " ".join(f"{b}:{counts.get(b, 0)}" for b in BASES + "-")


def sample_rows(run, tested, controls, rng):
  """The rows of one sample."""
  raw, classifier = run[1], run[3]
  bams, wanted = {}, {}
  from sample_runner import consensus_pairs as cp
  irma = cp.IrmaRun(raw)
  for seg in sorted({int(t["segment"]) for t in tested}):
    path = irma.bam(seg)
    if path is None:
      continue
    bams[seg] = pysam.AlignmentFile(path)
    name = irma.segment_name(seg)
    length = len(irma.plain(seg))
    changed = {int(t["position"]) for t in tested
               if int(t["segment"]) == seg and t["position"] != ""}
    pool = [p for p in range(1, length + 1) if p not in changed]
    wanted[seg] = (name, [(t, int(t["position"])) for t in tested
                          if int(t["segment"]) == seg and t["position"] != ""]
                   + [(None, p) for p in rng.sample(
                       pool, min(controls, len(pool)))])
  piles = {}
  for seg, (name, items) in wanted.items():
    for t, p in items:
      piles[(seg, p)] = pileup_bases(bams[seg], name, p)
  names = set().union(*[set(v) for v in piles.values()]) if piles else set()
  cats = categories(os.path.join(classifier, "reads.tsv.gz"), names)
  rows = []
  for seg, (name, items) in wanted.items():
    for t, p in items:
      d, o = row_of(piles[(seg, p)], cats)
      allc = d + o
      n_d, n_o = sum(d.values()), sum(o.values())
      base = t or {"sample_id": run[0], "segment": seg, "gene": "",
                   "group": "", "error": "unchanged", "kind": "",
                   "class_name": "", "before": "", "after": ""}
      call_o = call_from_counts(o)
      rows.append({c: base.get(c, "") for c in COLUMNS} | {
          "position": p, "reads_deletion": n_d, "reads_other": n_o,
          "share_deletion": round(n_d / (n_d + n_o), 4) if n_d + n_o else "",
          "bases_deletion": text(d), "bases_other": text(o),
          "call_all": call_from_counts(allc), "call_other": call_o,
          "outcome": outcome(call_o, base["before"], base["after"], allc)
          if t else ""})
  return rows


def work(job):
  """The rows of one sample (a worker of the pool); the controls drawn
  from a generator seeded by the seed and the sample, so that the rows do
  not depend on the order or the shard."""
  run, tested, controls, seed = job
  return sample_rows(run, tested, controls,
                     random.Random(f"{seed}:{run[0]}"))


def write_rows(path, rows):
  with open(path, "w", newline="") as handle:
    out = csv.DictWriter(handle, COLUMNS, delimiter="\t")
    out.writeheader()
    out.writerows(rows)


def merge(directory):
  rows = []
  for name in sorted(os.listdir(directory)):
    if name.startswith("allele_weight_positions.") and "of" in name:
      with open(os.path.join(directory, name), newline="") as handle:
        rows += list(csv.DictReader(handle, delimiter="\t"))
  write_rows(os.path.join(directory, "allele_weight_positions.tsv"), rows)
  print(f"{len(rows)} rows", file=sys.stderr)


def main():
  ap = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
  ap.add_argument("--samples")
  ap.add_argument("--positions", nargs="+")
  ap.add_argument("--out", required=True)
  ap.add_argument("--controls", type=int, default=30)
  ap.add_argument("--seed", type=int, default=1)
  ap.add_argument("--jobs", type=int, default=1,
                  help="samples at a time (processes)")
  ap.add_argument("--shard", default="1/1",
                  help="i/n: the i-th of n parts of the samples, for n "
                  "machines")
  ap.add_argument("--merge", action="store_true",
                  help="put the files of the shards of --out together")
  args = ap.parse_args()
  if args.merge:
    return merge(args.out)
  here = os.path.dirname(os.path.abspath(__file__))
  sys.path[:0] = [os.path.join(here, "..", "..", "..", "eval-tools",
                               "sample-runner")]
  tested = defaultdict(list)
  for path in args.positions:
    with open(path, newline="") as handle:
      for r in csv.DictReader(handle, delimiter="\t"):
        tested[r["sample_id"]].append(r)
  runs = {}
  with open(args.samples, newline="") as handle:
    for r in csv.reader(handle, delimiter="\t"):
      if r and len(r) > 3 and r[3] and r[0] in tested:
        runs[r[0]] = r
  i, n = (int(x) for x in args.shard.split("/"))
  mine = [s for k, s in enumerate(sorted(runs)) if k % n == i - 1]
  jobs = [(runs[s], [t for t in tested[s] if t["kind"] != "indel"],
           args.controls, args.seed) for s in mine]
  rows = []
  with Pool(args.jobs) as pool:
    for k, got in enumerate(pool.imap(work, jobs)):
      rows += got
      print(f"{k + 1}/{len(jobs)} {mine[k]}", file=sys.stderr, flush=True)
  os.makedirs(args.out, exist_ok=True)
  name = "allele_weight_positions.tsv" if n == 1 else \
      f"allele_weight_positions.{i}of{n}.tsv"
  write_rows(os.path.join(args.out, name), rows)


if __name__ == "__main__":
  main()
