# (c) 2026 Giorgio Gonnella
"""Score the end calls and categories of flucut against a simulation.

For each simulated read, compare what flucut says of its two ends (tags
fl and ol for the 5' end; fr and or for the 3' end, or ff and of for a
Uni12 primer found at the right end) and of the read (tag ct) with the
truth of the simulation (ends.tsv.gz, truth.tsv.gz): the origin of each
end (terminal, internal, no primer) and the category of the read (terminal_5p,
internal_5p, internal_3p, fragment, unplaced_fragment). Primer dimers
and joined reads are left out. A read flucut did not write is counted as
`not written`; one it wrote as several reads (run flucut with
--chimeras keep to avoid it) as `split`.

Usage:
  read-simulation score-end-calls <simulation dir> <trimmed reads> \\
      [<outdir>]
Output: precision and recall of the internal origin at each end, and of
each category (agreeing reads, reads flucut gave it, reads with it in
the truth), one line each. With <outdir>, also confusion.tsv (truth
against flucut for each end and for the category) and per_read.tsv (the
truth and the calls of each read, with the site, its distance from the
terminus, mismatches, tail and primer bases kept of each end).
"""

import csv
import gzip
import os
import sys
from collections import Counter

NOT_WRITTEN = "not written"
SPLIT = "split"
NO_PRIMER = "no primer"
INTERNAL = "internal"
CATEGORIES = ["terminal_5p", "internal_5p", "internal_3p", "fragment",
              "unplaced_fragment"]
# other spellings of a category in truth tables and reads of flucut, with
# its present name
STORED_CATEGORIES = {"full": "terminal_5p"}
END_NAMES = {"5p": ("fl", "ol", None, None),
             "3p": ("fr", "or", "ff", "of")}


def present_category(name):
  """The present name of a category, whichever spelling a truth table or
  a read of flucut has."""
  return STORED_CATEGORIES.get(name, name)


def read_tags(path):
  """The tags of each read flucut wrote, by read name: a list with the
  tags of each record (several for a split read)."""
  tags = {}
  with gzip.open(path, "rt") as f:
    for n, line in enumerate(f):
      if n % 4:
        continue
      fields = line.rstrip("\n").split("\t")
      name = fields[0][1:].split()[0]
      record = {t[:2]: t[5:] for t in fields[1:] if len(t) > 5}
      if "sp" in record:
        name = name.rpartition("_")[0]
      tags.setdefault(name, []).append(record)
  return tags


def calls(records):
  """The calls of flucut for a read: origin of the 5' end, of the 3'
  end, and the category."""
  if records is None:
    return (NOT_WRITTEN,) * 3
  if len(records) > 1:
    return (SPLIT,) * 3
  t = records[0]
  left = t.get("ol", "unknown") if "fl" in t else NO_PRIMER
  if "fr" in t:
    right = t.get("or", "unknown")
  elif "ff" in t:
    right = "Uni12 " + t.get("of", "unknown")
  else:
    right = NO_PRIMER
  return left, right, present_category(t.get("ct", "none"))


def load_truth(simdir):
  """The truth of each read (not a dimer or joined) as a dictionary:
  segment, kind, category, and for each end origin, site, distance,
  mismatches, tail, kept."""
  reads = {}
  with gzip.open(simdir + "/truth.tsv.gz", "rt") as f:
    for t in csv.DictReader(f, delimiter="\t"):
      if t["kind"] not in ("dimer", "joined"):
        reads[t["read"]] = {"segment": t["segment"], "kind": t["kind"],
                            "category": present_category(t["category"])}
  with gzip.open(simdir + "/ends.tsv.gz", "rt") as f:
    for e in csv.DictReader(f, delimiter="\t"):
      if e["read"] in reads:
        for column in ("origin", "site", "distance", "mismatches", "tail",
                       "kept"):
          reads[e["read"]][e["end"] + "_" + column] = e[column]
  return reads


def score(simdir, trimmed):
  """The rows of per_read (a list of dictionaries) with the truth and
  the calls of flucut."""
  tags = read_tags(trimmed)
  rows = []
  for name, t in load_truth(simdir).items():
    left, right, category = calls(tags.get(name))
    rows.append(dict(read=name, **t, flucut_5p=left, flucut_3p=right,
                     flucut_category=category))
  return rows


def confusion(rows):
  count = Counter()
  for r in rows:
    for end in ("5p", "3p"):
      count[end, r[end + "_origin"], r["flucut_" + end]] += 1
    count["category", r["category"], r["flucut_category"]] += 1
  return count


def precision_recall(rows, truth_col, flucut_col, value):
  agree = sum(r[truth_col] == value == r[flucut_col] for r in rows)
  said = sum(r[flucut_col] == value for r in rows)
  true = sum(r[truth_col] == value for r in rows)
  fmt = lambda x: "%.4f" % x if x is not None else "."  # noqa: E731
  return [agree, said, true, fmt(agree / said if said else None),
          fmt(agree / true if true else None)]


def score_lines(rows):
  lines = [["what", "value", "agree", "said", "truth", "precision",
            "recall"]]
  for end in ("5p", "3p"):
    lines.append([end + "_origin", INTERNAL] + precision_recall(
        rows, end + "_origin", "flucut_" + end, INTERNAL))
  for c in CATEGORIES:
    lines.append(["category", c] + precision_recall(
        rows, "category", "flucut_category", c))
  return lines


def write_outputs(outdir, rows):
  os.makedirs(outdir, exist_ok=True)
  with open(outdir + "/confusion.tsv", "w") as f:
    f.write("what\ttruth\tflucut\treads\n")
    for key, n in sorted(confusion(rows).items()):
      f.write("\t".join(key) + "\t%d\n" % n)
  with open(outdir + "/per_read.tsv", "w") as f:
    w = csv.DictWriter(f, fieldnames=list(rows[0]), delimiter="\t")
    w.writeheader()
    w.writerows(rows)


def main(argv=None):
  argv = argv if argv is None else argv
  if len(argv) not in (2, 3):
    sys.exit(__doc__)
  rows = score(argv[0], argv[1])
  for line in score_lines(rows):
    print("\t".join(map(str, line)))
  if len(argv) == 3 and rows:
    write_outputs(argv[2], rows)


if __name__ == "__main__":
  main()
