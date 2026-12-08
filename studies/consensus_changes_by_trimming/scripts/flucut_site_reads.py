"""The base of each read at an examined position, by what flucut says of
the read's Uni12 end (the flucut arm given the isolate's records, so
that its positions are those of the alignments; without such an arm the
table is empty).

Each read of the untrimmed run whose primary alignment covers the
position, and which flucut wrote in one piece, is put in a class by the
tags of its trimmed copy:

  internal_covering   left end internal, and the position lies in the
                      bases of the primer and its tail (setting
                      primer_tail) before the first template base: the
                      primer bases are at the position
  internal_template   left end internal, the position at or after the
                      first template base: the read carries template
  terminal            left end at the start of a segment
  unknown             left end not located (also: no 5' primer)

then counted by the base it carries (A, C, G, T, - = deletion).

Usage: python3 flucut_site_reads.py results/consensus_differences.tsv
"""

import csv
import sys

import pysam

import trimmed_runs as tr

BASES = "ACGT-"


def read_class(tag, record, p, primer_and_tail):
  if tag.get("ol") == "internal":
    ref, pos = tag["ml"]
    if ref == record and 1 <= pos - p <= primer_and_tail:
      return "internal_covering"
    return "internal_template"
  return "terminal" if tag.get("ol") == "terminal" else "unknown"


def main():
  print("\t".join(["run", "segment", "record", "position", "strands",
                   "class", "reads"] + [f"n_{b}" for b in "ACGTD"]))
  cache = {}
  arm = tr.isolate_arm()
  if arm is None:
    return    # no flucut arm on the coordinates of the alignments
  primer_and_tail = len(next(iter(tr.left_primer().values()))) + \
      tr.setting("primer_tail")
  for e in csv.DictReader(open(sys.argv[1]), delimiter="\t"):
    if e["type"] == "ins":
      continue
    run, rec, p = e["run"], e["record"], int(e["position"])
    if run not in cache:
      cache[run] = tr.flucut_tags(run, arm)
    tags, split = cache[run]
    bam = pysam.AlignmentFile(tr.run_file(run, tr.UNTRIMMED, "bam"), "rb")
    groups = {}
    skipped = 0
    for read in bam.fetch(rec, p - 1, p):
      if read.is_secondary or read.is_supplementary or read.is_unmapped:
        continue
      b = None
      for q, r in read.get_aligned_pairs():
        if r == p - 1:
          b = "-" if q is None else read.query_sequence[q].upper()
      name = read.query_name
      if b is None or name not in tags:
        skipped += 1
        continue
      c = read_class(tags[name], rec, p, primer_and_tail)
      s = "minus" if read.is_reverse else "plus"
      for key in ((c, s), (c, "both")):
        groups.setdefault(key, []).append(b)
    for (c, s), bs in sorted(groups.items()):
      print("\t".join(map(str, [run, e["segment"], rec, p, s, c, len(bs)] +
                              [bs.count(b) for b in BASES])))


if __name__ == "__main__":
  sys.exit(main())
