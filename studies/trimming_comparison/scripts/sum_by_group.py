"""Sum the read-by-read comparison of each input file by group.

Usage:
  python3 sum_by_group.py <files.tsv>

<files.tsv>: the comparison of each input file (columns group, label and
the counts of compare_trimmed.py). Output (standard output): one row per
group, with the files and the sums of the counts, and the share of the
reads which differ; sorted by group.
"""

import sys


def sum_by_group(header, rows):
  """the header and rows of the sums"""
  numeric = header[2:]
  sums = {}
  for r in rows:
    s = sums.setdefault(r[0], [0] * (len(numeric) + 1))
    s[0] += 1
    for i, v in enumerate(r[2:]):
      s[i + 1] += int(v)
  out = [["group", "files"] + numeric + ["reads_differ_share"]]
  i_in = numeric.index("reads_in")
  i_diff = numeric.index("reads_differ")
  for group in sorted(sums):
    s = sums[group]
    share = s[i_diff + 1] / s[i_in + 1] if s[i_in + 1] else 0.0
    out.append([group] + [str(v) for v in s] + ["%.4f" % share])
  return out


def main():
  with open(sys.argv[1]) as f:
    header = f.readline().rstrip("\n").split("\t")
    rows = [line.rstrip("\n").split("\t") for line in f]
  for row in sum_by_group(header, rows):
    print("\t".join(row))


if __name__ == "__main__":
  main()
