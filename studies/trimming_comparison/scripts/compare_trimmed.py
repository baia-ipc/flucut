"""Compare two trimmings of the same reads, read by read.

For each input read, the bases kept by trimming A and by trimming B are
located in it (every written read is a piece of its input read), and the
bases kept by one and not the other are classed by what they are:

- with a truth (simulated reads, truth.tsv.gz of
  benchmark/simulation/simulate.py): by their label there: f flank,
  t primer tail, p primer terminus, i primer bases at the internal
  priming site, T template;
- without one (sequenced reads): by where they lie against the conserved
  terminus found at that end of the read (an edlib alignment of the two
  termini of influenza A, at most two errors, in the outer bases of the
  read, independent of flucut): outward of it (flank or tail), the
  terminus itself, or inward of it (template). Bases at an end where no
  terminus is found are "unlocated"; bases between two kept pieces are
  "interior".

"removed" counts the bases kept by A and not by B; "kept" the bases kept
by B and not by A: template bases in "removed" are template B loses
against A.

Usage:
  python3 compare_trimmed.py <input reads> <trimmed A> <trimmed B>
      <label> [--truth <truth.tsv.gz>] [--end-region N] [--virus A]
      [--reads-out <tsv>] [--no-header]

Output: one TSV line (with a header) on the standard output. With
--reads-out, each read which differs, with its classes, is written to
that file (sorted by read name).
"""

import argparse
import gzip

import edlib

from studylib.pieces import kept_positions, kept_sets, read_fastq

# the conserved termini at the read ends, by virus (only influenza A:
# the classes without a truth are defined for its termini)
TERMINI = {"A": ["AGCRAAAGCAGG", "AGTAGAAACAAGG"]}
COMPLEMENT = str.maketrans("ACGTRYN", "TGCAYRN")
IUPAC = [("R", "A"), ("R", "G"), ("Y", "C"), ("Y", "T"),
         ("N", "A"), ("N", "C"), ("N", "G"), ("N", "T")]
CLASSES = ["flank_or_tail", "terminus", "template", "internal",
           "unlocated", "interior"]
TRUTH_CLASS = {"f": "flank_or_tail", "t": "flank_or_tail",
               "p": "terminus", "i": "internal", "T": "template"}


def revcomp(seq):
  return seq.translate(COMPLEMENT)[::-1]


def terminus_at(read, start_end, region, termini):
  """the bounds (from, to) of the conserved terminus found in the outer
  <region> bases of the start (start_end True) or the end of <read>, in
  read coordinates; None if none with at most two errors"""
  if start_end:
    window = read[:region]
    queries = termini
  else:
    window = read[-region:] if len(read) > region else read
    queries = [revcomp(t) for t in termini]
  offset = 0 if start_end else len(read) - len(window)
  best = None
  for q in queries:
    a = edlib.align(q, window, mode="HW", task="locations", k=2,
                    additionalEqualities=IUPAC)
    if a["editDistance"] < 0:
      continue
    # the outermost of the best locations
    locs = a["locations"]
    loc = min(locs) if start_end else max(locs)
    cand = (a["editDistance"], loc[0] + offset, loc[1] + 1 + offset)
    if best is None or cand[0] < best[0]:
      best = cand
  return None if best is None else (best[1], best[2])


def classify_untruthed(read, positions, other, region, termini):
  """the classes of <positions> (a set) of <read>, from the termini;
  <other>: the positions kept by the other trimming. A position outward
  of all of <other> is at an end of the read (the start or the end:
  by the half of the read, if <other> is empty); one inside it lies
  between two pieces (interior)"""
  counts = dict.fromkeys(CLASSES, 0)
  lo = min(other) if other else None
  hi = max(other) if other else None
  found = {}
  for pos in positions:
    if other:
      if lo < pos < hi:
        counts["interior"] += 1
        continue
      at_start = pos < lo
    else:
      at_start = pos < len(read) / 2
    if at_start not in found:
      found[at_start] = terminus_at(read, at_start, region, termini)
    t = found[at_start]
    if t is None:
      counts["unlocated"] += 1
    elif t[0] <= pos < t[1]:
      counts["terminus"] += 1
    elif (at_start and pos < t[0]) or (not at_start and pos >= t[1]):
      counts["flank_or_tail"] += 1
    else:
      counts["template"] += 1
  return counts


def classify_truth(labels, positions):
  counts = dict.fromkeys(CLASSES, 0)
  for pos in positions:
    counts[TRUTH_CLASS[labels[pos]]] += 1
  return counts


def read_truth(path):
  """the base labels of each simulated read"""
  truth = {}
  with gzip.open(path, "rt") as f:
    f.readline()
    for line in f:
      fields = line.rstrip("\n").split("\t")
      truth[fields[0]] = fields[4]
  return truth


def compare(inputs, pieces_a, pieces_b, truth, region, termini):
  """the counts of the comparison, and the rows of the reads which
  differ"""
  c = {"reads_in": 0, "written_a": 0, "written_b": 0, "bases_a": 0,
       "bases_b": 0, "reads_differ": 0, "only_a": 0, "only_b": 0,
       "not_found": 0}
  for k in CLASSES:
    c["removed_" + k] = 0
    c["kept_" + k] = 0
  rows = []
  for name, read in inputs:
    c["reads_in"] += 1
    pa = pieces_a.get(name, [])
    pb = pieces_b.get(name, [])
    c["written_a"] += bool(pa)
    c["written_b"] += bool(pb)
    c["only_a"] += bool(pa) and not pb
    c["only_b"] += bool(pb) and not pa
    ka = kept_positions(read, pa)
    kb = kept_positions(read, pb)
    if ka is None or kb is None:
      c["not_found"] += 1
      continue
    c["bases_a"] += len(ka)
    c["bases_b"] += len(kb)
    if ka == kb:
      continue
    c["reads_differ"] += 1
    removed = ka - kb
    kept = kb - ka
    if truth is not None:
      r = classify_truth(truth[name], removed)
      k = classify_truth(truth[name], kept)
    else:
      r = classify_untruthed(read, removed, kb, region, termini)
      k = classify_untruthed(read, kept, ka, region, termini)
    for cls in CLASSES:
      c["removed_" + cls] += r[cls]
      c["kept_" + cls] += k[cls]
    rows.append([name, str(len(read)), str(len(ka)), str(len(kb))] +
                [str(r[cls]) for cls in CLASSES] +
                [str(k[cls]) for cls in CLASSES])
  return c, rows


def main():
  parser = argparse.ArgumentParser()
  parser.add_argument("inputs")
  parser.add_argument("a")
  parser.add_argument("b")
  parser.add_argument("label")
  parser.add_argument("--truth")
  parser.add_argument("--end-region", type=int, default=160)
  parser.add_argument("--virus", default="A")
  parser.add_argument("--reads-out")
  parser.add_argument("--no-header", action="store_true")
  args = parser.parse_args()
  truth = read_truth(args.truth) if args.truth else None
  if truth is None and args.virus not in TERMINI:
    parser.error(f"reads of influenza {args.virus} can only be compared "
                 "with a truth (--truth)")
  c, rows = compare(read_fastq(args.inputs), kept_sets(args.a),
                    kept_sets(args.b), truth, args.end_region,
                    TERMINI.get(args.virus))
  columns = list(c)
  if not args.no_header:
    print("\t".join(["label"] + columns))
  print("\t".join([args.label] + [str(c[k]) for k in columns]))
  if args.reads_out:
    with open(args.reads_out, "w") as f:
      f.write("\t".join(["read", "length", "kept_a", "kept_b"] +
                        ["removed_" + k for k in CLASSES] +
                        ["kept_" + k for k in CLASSES]) + "\n")
      for row in sorted(rows):
        f.write("\t".join(row) + "\n")


if __name__ == "__main__":
  main()
