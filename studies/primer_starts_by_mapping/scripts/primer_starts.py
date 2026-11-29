"""Where the reads that start with an influenza B primer were primed, from
the mapping of the raw reads to the references of the run, independent
of flucut's own primer search.

A read starts with a primer when its first bases, as sequenced, hold the
template part of one of the IBV-GA2 primers (the conserved terminus and
the bases after it, 14 to 18 bases, read from flucut's primers.yaml) with
at most MAX_MISMATCHES mismatches, after at most MAX_OFFSET bases (what
is left of the primer tail). A read mapped on the plus strand is checked
for the primers of the left end, one on the minus strand for those of
the right end. The primer's first template base is placed on the
reference from the read's 5' end (its mapping start, minus the clipped
bases); it is terminal within TERMINAL bases of its end of the
reference, internal otherwise.

At each internal position where at least MIN_SITE_READS reads start with
a primer, the reads starting there are compared with the reads spanning
it (covering the primer's bases and SPAN_FLANK bases on each side): the
majority base of each group at each position of the primer. A position
where they differ is one where the primer, not the template, wrote the
reads that start there; that is internal priming as in influenza A
(I351K). The start counts are set against the reads starting at the
positions around the site (any read, with a primer or not): on
fragmented reads any position is a read start.

Usage: python primer_starts.py <primers.yaml> <mapped dir> <out dir>
       <sample>...
Input: <mapped dir>/<sample>.bam, <sample>.refs.fasta (the step map). The
column run of the tables names the sample.
Output, in <out dir>: primer_starts.tsv (reads with a primer start, by
run, segment, end and whether the primer is one of the segment's own
pair), primer_internal_sites.tsv (positions with internal primer starts,
at least MIN_SITE_READS reads), primer_site_bases.tsv (the bases of the
reads starting at those sites, read from the reads themselves, against
the spanning reads), primer_terminal_bases.tsv (at each segment end, the
TOP_BASES commonest primer sequences the terminal reads carry, as
sequenced, and the primer each is closest to).
"""
import collections
import csv
import os
import re
import statistics
import subprocess
import sys

MAX_MISMATCHES = 2
MAX_OFFSET = 3
TERMINAL = 20
MIN_SITE_READS = 10
SPAN_FLANK = 10
TOP_BASES = 3
SAMTOOLS = os.environ.get("SAMTOOLS", "samtools")
COMP = str.maketrans("ACGTN", "TGCAN")
CIGAR = re.compile(r"(\d+)([MIDNSHP=X])")


def revcomp(s):
  return s.translate(COMP)[::-1]


def read_primers(path):
  """The influenza B primers of primers.yaml: name, end, template part
    (bases), segments."""
  records, cur = [], None
  for line in open(path):
    line = line.rstrip("\n")
    if not line.strip() or line.lstrip().startswith("#"):
      continue
    m = re.match(r"^(- )?\s*(\w+): (.*)$", line)
    if not m:
      continue
    if m.group(1):
      cur = {}
      records.append(cur)
    cur[m.group(2)] = m.group(3).strip()
  seqs = {r["sequence"]: r["bases"] for r in records if "sequence" in r}
  primers = []
  for r in records:
    if "primer" not in r or r.get("virus") != "B":
      continue
    bases = "".join(seqs.get(t, t) for t in r["terminus"].split())
    primers.append({"name": r["primer"], "end": r["end"],
            "bases": bases, "segments": r["segments"].split()})
  return primers


def best_primer(head, primers, gene):
  """The primer the read starts with: fewest mismatches, then a primer
    of the segment <gene> the read is mapped to (the primers of the
    cocktail share their terminus, so a read often matches two equally),
    then the smallest offset; None if none matches."""
  best = None
  for p in primers:
    n = len(p["bases"])
    own = gene in p["segments"]
    for o in range(MAX_OFFSET + 1):
      part = head[o:o + n]
      if len(part) < n:
        break
      mm = sum(1 for a, b in zip(part, p["bases"]) if a != b)
      if mm > MAX_MISMATCHES:
        continue
      key = (mm, not own, o)
      if best is None or key < best[3]:
        best = (p, o, mm, key)
  return best


def cigar_parts(cigar):
  ops = [(int(n), op) for n, op in CIGAR.findall(cigar)]
  lead = ops[0][0] if ops and ops[0][1] == "S" else 0
  trail = ops[-1][0] if ops and ops[-1][1] == "S" else 0
  span = sum(n for n, op in ops if op in "MDN=X")
  return ops, lead, trail, span


def ref_bases(pos, ops, seq):
  """{reference position (1-based): read base} of an alignment."""
  out, r, q = {}, pos, 0
  for n, op in ops:
    if op in "M=X":
      for k in range(n):
        out[r + k] = seq[q + k]
      r += n
      q += n
    elif op in "IS":
      q += n
    elif op in "DN":
      r += n
  return out


def alignments(bam, region=None):
  cmd = [SAMTOOLS, "view", "-F", "0x904", bam] + ([region] if region else [])
  p = subprocess.Popen(cmd, stdout=subprocess.PIPE, text=True, bufsize=1 << 20)
  for line in p.stdout:
    f = line.split("\t", 10)
    yield f[0], int(f[1]), f[2], int(f[3]), f[5], f[9]
  p.wait()


def read_lengths(fasta):
  lengths, name = {}, None
  for line in open(fasta):
    if line.startswith(">"):
      name = line[1:].split()[0]
      lengths[name] = 0
    else:
      lengths[name] += len(line.strip())
  return lengths


def scan(bam, lengths, primers):
  """Primer starts and 5' read ends of every primary alignment."""
  by_end = {"left": [p for p in primers if p["end"] == "left"],
       "right": [p for p in primers if p["end"] == "right"]}
  starts = collections.Counter()      # (gene, end, cls, own) -> reads
  sites = collections.defaultdict(list)  # (gene, end, pos) -> [(name, primer)]
  five = collections.Counter()        # (gene, end, pos) -> reads (any)
  carried_ends = collections.Counter()  # (gene, end, bases, primer) -> reads
  total = collections.Counter()       # gene -> reads
  head_len = MAX_OFFSET + max(len(p["bases"]) for p in primers)
  for name, flag, gene, pos, cigar, seq in alignments(bam):
    ops, lead, trail, span = cigar_parts(cigar)
    total[gene] += 1
    if flag & 16:
      end, s, p5 = "right", revcomp(seq), pos + span - 1 + trail
    else:
      end, s, p5 = "left", seq, pos - lead
    five[(gene, end, p5)] += 1
    hit = best_primer(s[:head_len], by_end[end], gene)
    if hit is None:
      continue
    p, o = hit[0], hit[1]
    at = p5 + o if end == "left" else p5 - o
    terminal = at <= TERMINAL if end == "left" else \
      at > lengths[gene] - TERMINAL
    cls = "terminal" if terminal else "internal"
    starts[(gene, end, cls, gene in p["segments"])] += 1
    if terminal:
      carried_ends[(gene, end, s[o:o + len(p["bases"])], p["name"])] += 1
    if not terminal:
      # the bases the read carries over the primer, on the plus
      # strand of the reference, from the read itself (the mapping
      # clips the primer bases which differ from the template)
      n = len(p["bases"])
      carried = s[o:o + n] if end == "left" else revcomp(s[o:o + n])
      sites[(gene, end, at)].append((name, flag, p, carried))
  return starts, sites, five, total, carried_ends


def site_bases(bam, gene, end, at, primer, starts):
  """Majority base at each primer position: the reads starting at the
    site (<starts>: (name, flag, bases carried over the primer)) against
    the reads spanning it."""
  n = len(primer["bases"])
  span = range(at, at + n) if end == "left" else range(at - n + 1, at + 1)
  lo, hi = span[0] - SPAN_FLANK, span[-1] + SPAN_FLANK
  expected = primer["bases"] if end == "left" else revcomp(primer["bases"])
  groups = {"start": collections.defaultdict(collections.Counter),
       "spanning": collections.defaultdict(collections.Counter)}
  for _, _, carried in starts:
    for k, i in enumerate(span):
      groups["start"][i][carried[k]] += 1
  n_spanning = 0
  want_reverse = end == "right"
  for name, flag, _, pos, cigar, seq in alignments(
      bam, "%s:%d-%d" % (gene, lo, hi)):
    if bool(flag & 16) != want_reverse:
      continue
    ops, lead, trail, rspan = cigar_parts(cigar)
    if not (pos <= lo and pos + rspan - 1 >= hi):
      continue
    n_spanning += 1
    b = ref_bases(pos, ops, seq)
    for i in span:
      groups["spanning"][i][b.get(i, "-")] += 1
  rows = []
  for k, i in enumerate(span):
    row = [i, expected[k]]
    for g in ("start", "spanning"):
      c = groups[g][i]
      tot = sum(c.values())
      base, cnt = c.most_common(1)[0] if c else ("NA", 0)
      row += [base, cnt, tot]
    rows.append(row)
  return rows


def main(primers_yaml, mapped_dir, out_dir, runs):
  primers = read_primers(primers_yaml)
  f1 = open(os.path.join(out_dir, "primer_starts.tsv"), "w")
  f2 = open(os.path.join(out_dir, "primer_internal_sites.tsv"), "w")
  f3 = open(os.path.join(out_dir, "primer_site_bases.tsv"), "w")
  f4 = open(os.path.join(out_dir, "primer_terminal_bases.tsv"), "w")
  w1, w2, w3, w4 = (csv.writer(f, delimiter="\t", lineterminator="\n")
           for f in (f1, f2, f3, f4))
  w4.writerow(["run", "gene", "end", "bases", "primer", "reads",
        "reads_at_end"])
  w1.writerow(["run", "gene", "end", "class", "own_primer", "reads",
        "reads_mapped"])
  w2.writerow(["run", "gene", "end", "position", "primer", "primer_reads",
        "reads_starting_here", "median_starts_around",
        "positions_differing"])
  w3.writerow(["run", "gene", "end", "site", "position", "primer_base",
        "start_base", "start_count", "start_reads",
        "spanning_base", "spanning_count", "spanning_reads"])
  for run in runs:
    bam = os.path.join(mapped_dir, run + ".bam")
    lengths = read_lengths(os.path.join(mapped_dir, run + ".refs.fasta"))
    starts, sites, five, total, carried_ends = scan(bam, lengths,
                            primers)
    by_end = collections.defaultdict(list)
    for (gene, end, bases, name), n in carried_ends.items():
      by_end[(gene, end)].append((-n, bases, name))
    for (gene, end) in sorted(by_end):
      total_end = -sum(x[0] for x in by_end[(gene, end)])
      for n, bases, name in sorted(by_end[(gene, end)])[:TOP_BASES]:
        w4.writerow([run, gene, end, bases, name, -n, total_end])
    for key in sorted(starts, key=lambda k: (k[0], k[1], k[2], not k[3])):
      w1.writerow([run, key[0], key[1], key[2],
            "yes" if key[3] else "no", starts[key],
            total[key[0]]])
    for (gene, end, at) in sorted(sites):
      reads = sites[(gene, end, at)]
      if len(reads) < MIN_SITE_READS:
        continue
      primer = collections.Counter(p["name"] for _, _, p, _ in reads)
      name = primer.most_common(1)[0][0]
      p = next(x for x in primers if x["name"] == name)
      around = [five[(gene, end, i)] for i in range(at - 50, at + 51)
           if i != at]
      rows = site_bases(bam, gene, end, at, p,
               [(n, f, c) for n, f, q, c in reads
               if q["name"] == name])
      differing = sum(1 for r in rows if r[2] != "NA" and
              r[5] != "NA" and r[2] != r[5])
      w2.writerow([run, gene, end, at, name, len(reads),
            five[(gene, end, at)], statistics.median(around),
            differing])
      for r in rows:
        w3.writerow([run, gene, end, at] + r)
  for f in (f1, f2, f3, f4):
    f.close()


if __name__ == "__main__":
  if len(sys.argv) < 5:
    sys.exit(__doc__)
  main(sys.argv[1], sys.argv[2], sys.argv[3], sys.argv[4:])
