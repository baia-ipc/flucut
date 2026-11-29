#!/usr/bin/env python3
# (c) 2026 Giorgio Gonnella
"""How much shorter than the distance between its mapped ends a read
without an internal deletion is, by segment and by read identity.

The shortfall of an amplicon is the distance between the reference
positions of its two ends less the length of its template: the bases the
read lost to deletions, less those it gained by insertions. flucut takes
a read for one with an internal deletion only when the shortfall is
larger than an allowance (junction_expected() in
src/seq/reads/junction.c); this measures what the indels of real reads
give, so that the allowance can be set above it.

The input is the per-read table of each sample (reads.tsv.gz of
amplicon-classifier): every amplicon with both ends at a terminus
(left_origin and right_origin "terminal") and no deletion of 100 bases
or more found by the mapping. Its identity (1 - errors / aligned bases)
puts it in an identity class.

Output (TSV, to stdout), one row per segment and identity class, and one
per segment over all classes ("all"): amplicons; the 0.1st, 1st, 50th, 90th,
99th and 99.9th percentiles of the shortfall; the share of amplicons whose
shortfall is at least each floor of --floors; and the share that passes
the allowance of flucut today, max(100, distance / 10).

Usage:
  deletion-reads indel-shortfall <samples.tsv> <references.fasta>
      [--floors LIST]
      [--jobs N]

<samples.tsv>: the samples of a dataset, with a column processed_dir (the
sample folder of sample-runner; its classifier/reads.tsv.gz is read)
(datasets/<dataset>/samples.tsv). <references.fasta>: the records the
classifier mapped to; the segment of each record is read from
"segment N" in its description.
"""

import argparse
import gzip
import multiprocessing
import re
import sys
from collections import Counter, defaultdict

SEGMENTS = {1: "PB2", 2: "PB1", 3: "PA", 4: "HA", 5: "NP", 6: "NA",
            7: "M", 8: "NS"}
# identity classes: lower bounds, the highest first
CLASSES = [(0.99, ">=99%"), (0.98, "98-99%"), (0.96, "96-98%"),
           (0.94, "94-96%"), (0.90, "90-94%"), (0.0, "<90%")]
SHORTFALL_MIN, SHORTFALL_MAX = -500, 3000


def segments_of(fasta):
  """The segment name of each record of <fasta>."""
  out = {}
  with open(fasta) as f:
    for line in f:
      if line.startswith(">"):
        name = line[1:].split()[0]
        m = re.search(r"segment (\d)", line)
        out[name] = SEGMENTS[int(m.group(1))] if m else "?"
  return out


def class_of(identity):
  for low, label in CLASSES:
    if identity >= low:
      return label
  return CLASSES[-1][1]


def count_sample(args):
  """Histograms of the shortfall, by (segment, class), and the counts of
  amplicons passing today's allowance, for the per-read table <path>."""
  path, segment_of = args
  hist = defaultdict(Counter)
  gate = Counter()
  with gzip.open(path, "rt") as f:
    col = {c: i for i, c in enumerate(f.readline().rstrip("\n").split("\t"))}
    for line in f:
      r = line.rstrip("\n").split("\t")
      if (r[col["left_origin"]] != "terminal" or
          r[col["right_origin"]] != "terminal" or
          r[col["deletions"]] != "."):
        continue
      distance = int(r[col["right_position"]]) - int(r[col["left_position"]])
      shortfall = distance - int(r[col["template_length"]])
      shortfall = min(max(shortfall, SHORTFALL_MIN), SHORTFALL_MAX)
      key = (segment_of.get(r[col["reference"]], "?"),
             class_of(float(r[col["identity"]])))
      hist[key][shortfall] += 1
      if shortfall > max(100, distance // 10):
        gate[key] += 1
  return hist, gate


def quantile(hist, total, q):
  target = q * total
  seen = 0
  for value in sorted(hist):
    seen += hist[value]
    if seen >= target:
      return value
  return None


def main():
  p = argparse.ArgumentParser()
  p.add_argument("samples")
  p.add_argument("references")
  p.add_argument("--floors", default="15,20,30,40,50,60,80,100")
  p.add_argument("--jobs", type=int, default=16)
  a = p.parse_args()
  floors = [int(x) for x in a.floors.split(",")]
  segment_of = segments_of(a.references)
  with open(a.samples) as f:
    col = {c: i for i, c in enumerate(f.readline().rstrip("\n").split("\t"))}
    paths = [line.rstrip("\n").split("\t")[col["processed_dir"]] +
             "/classifier/reads.tsv.gz" for line in f if line.strip()]
  hist = defaultdict(Counter)
  gate = Counter()
  with multiprocessing.Pool(a.jobs) as pool:
    for h, g in pool.imap_unordered(count_sample,
                                    [(x, segment_of) for x in paths]):
      for key, c in h.items():
        hist[key].update(c)
        hist[(key[0], "all")].update(c)
      for key, n in g.items():
        gate[key] += n
        gate[(key[0], "all")] += n
  order = list(SEGMENTS.values())
  labels = [label for _, label in CLASSES] + ["all"]
  out = sys.stdout
  out.write("segment\tidentity\tamplicons\tp0.1\tp1\tp50\tp90\tp99\tp99.9\t" +
            "\t".join(f"share_ge_{x}" for x in floors) +
            "\tshare_present_allowance\n")
  for segment in order:
    for label in labels:
      h = hist.get((segment, label))
      if not h:
        continue
      total = sum(h.values())
      qs = [quantile(h, total, q) for q in (0.001, 0.01, 0.5, 0.9, 0.99, 0.999)]
      shares = [sum(n for v, n in h.items() if v >= x) / total
                for x in floors]
      out.write(f"{segment}\t{label}\t{total}\t" +
                "\t".join(str(q) for q in qs) + "\t" +
                "\t".join(f"{s:.5f}" for s in shares) +
                f"\t{gate[(segment, label)] / total:.5f}\n")


if __name__ == "__main__":
  main()
