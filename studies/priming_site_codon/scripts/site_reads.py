"""Count the codon at the priming site in the reads of one mapping.

Reads a SAM stream (the reads mapped to the reference of the site, its
codon masked) and classifies every primary alignment that covers the
codon:

  primed    the read's own 5' end maps at most --window bases from the
            first base of the site: a read primed there;
  spanning  otherwise, the read has at least --flank aligned reference
            bases on each side of the codon: a read that came through
            the site from further upstream and carries the template.

For each class it counts the reads by the bases aligned to the three
codon positions (from the CIGAR): "indel" for a read with a deletion
inside the codon, "incomplete" for one not aligned over all three.

Read starts are common everywhere on a fragmented library, so a start
at the site means priming only if starts elsewhere are rarer. The 5'
ends of all primary alignments are therefore counted in windows of
2 * window + 1 bases tiled over the reference; rows of class
"background" give the mapped reads, the starts in the window centred
on the site and the median over the tiled windows.

Usage: site_reads.py --codon <0-based> --site <0-based> --window N
                     --flank N --sample S --read-set R < in.sam
Output: sample, read_set, class, codon, reads.
"""

import argparse
import collections
import re
import sys

CIGAR = re.compile(r"(\d+)([MIDNSHP=X])")
COLUMNS = ["sample", "read_set", "class", "codon", "reads"]


def bases_at(pos, cigar, seq, targets):
  """the read bases aligned to each reference position of <targets>
  (0-based; the alignment starts at <pos>): a base, or "indel" for a
  position in a deletion; a position the alignment does not reach is
  left out"""
  out = {}
  want = set(targets)
  r, q = pos, 0
  for n, op in CIGAR.findall(cigar):
    n = int(n)
    if op in "M=X":
      for k in range(n):
        if r + k in want:
          out[r + k] = seq[q + k]
      r += n
      q += n
    elif op in "DN":
      for k in range(n):
        if r + k in want:
          out[r + k] = "indel"
      r += n
    elif op in "IS":
      q += n
  return out


def ref_span(pos, cigar):
  """(start, end) on the reference, 0-based, end excluded"""
  end = pos
  for n, op in CIGAR.findall(cigar):
    if op in "M=XDN":
      end += int(n)
  return pos, end


def classify(start, end, five, codon, site, window, flank):
  """the class of an alignment over the codon, or None"""
  if not (start <= codon and end >= codon + 3):
    return None
  if abs(five - site) <= window:
    return "primed"
  if codon - start >= flank and end - (codon + 3) >= flank:
    return "spanning"
  return None


def codon_read(pos, cigar, seq, codon):
  b = bases_at(pos, cigar, seq, [codon, codon + 1, codon + 2])
  if len(b) < 3:
    return "incomplete"
  if "indel" in b.values():
    return "indel"
  return "".join(b[codon + k] for k in range(3)).upper()


def median_window(starts, reflen, width):
  """the median (upper) count of 5' ends in windows of <width> tiled
  over the reference"""
  windows = collections.Counter()
  for p, n in starts.items():
    windows[p // width] += n
  if reflen:
    counted = sorted(windows.get(i, 0)
                     for i in range((reflen + width - 1) // width))
  else:
    counted = sorted(windows.values())
  return counted[len(counted) // 2] if counted else 0


def count(lines, codon, site, window, flank):
  """(Counter of (class, codon), Counter of 5' ends, reference length,
  mapped reads)"""
  counts = collections.Counter()
  starts = collections.Counter()
  reflen = mapped = 0
  for line in lines:
    if line.startswith("@"):
      if line.startswith("@SQ"):
        for f in line.split("\t"):
          if f.startswith("LN:"):
            reflen = max(reflen, int(f[3:]))
      continue
    f = line.rstrip("\n").split("\t")
    if len(f) < 11:
      continue
    flag = int(f[1])
    if flag & 0x904 or f[5] == "*":   # unmapped, secondary, supplementary
      continue
    pos, cigar, seq = int(f[3]) - 1, f[5], f[9]
    start, end = ref_span(pos, cigar)
    five = end - 1 if flag & 0x10 else start
    mapped += 1
    starts[five] += 1
    cls = classify(start, end, five, codon, site, window, flank)
    if cls:
      counts[(cls, codon_read(pos, cigar, seq, codon))] += 1
  return counts, starts, reflen, mapped


def main():
  p = argparse.ArgumentParser()
  for name in ("codon", "site", "window", "flank"):
    p.add_argument("--" + name, type=int, required=True)
  p.add_argument("--sample", required=True)
  p.add_argument("--read-set", required=True)
  a = p.parse_args()
  counts, starts, reflen, mapped = count(sys.stdin, a.codon, a.site,
                                         a.window, a.flank)
  at_site = sum(starts.get(q, 0)
                for q in range(a.site - a.window, a.site + a.window + 1))
  median = median_window(starts, reflen, 2 * a.window + 1)
  print("\t".join(COLUMNS))
  rows = sorted(counts.items(), key=lambda x: (x[0][0], -x[1], x[0][1]))
  for (cls, codon), n in rows:
    print(f"{a.sample}\t{a.read_set}\t{cls}\t{codon}\t{n}")
  for name, n in (("mapped_reads", mapped), ("site_window", at_site),
                  ("median_window", median)):
    print(f"{a.sample}\t{a.read_set}\tbackground\t{name}\t{n}")


if __name__ == "__main__":
  main()
