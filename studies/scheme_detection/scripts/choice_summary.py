"""Sum the choice table by protocol.

Usage:
  python3 choice_summary.py <choice.tsv>

Output (standard output, sorted by protocol and scheme chosen): for each
protocol, expected scheme, scheme chosen and outcome, the samples, and
how many of them are correct, wrong or of unknown protocol.
"""

import sys


def summarise(header, rows):
  i = {c: header.index(c) for c in
       ("protocol", "expected", "chosen", "outcome", "correct")}
  counts = {}
  for r in rows:
    key = (r[i["protocol"]], r[i["expected"]], r[i["chosen"]],
           r[i["outcome"]])
    c = counts.setdefault(key, {"yes": 0, "no": 0, "-": 0})
    c[r[i["correct"]]] += 1
  out = [["protocol", "expected", "chosen", "outcome", "samples",
          "correct", "wrong", "not_known"]]
  for key in sorted(counts):
    c = counts[key]
    out.append(list(key) + [str(sum(c.values())), str(c["yes"]),
                            str(c["no"]), str(c["-"])])
  return out


def main():
  with open(sys.argv[1]) as f:
    header = f.readline().rstrip("\n").split("\t")
    rows = [line.rstrip("\n").split("\t") for line in f]
  for row in summarise(header, rows):
    print("\t".join(row))


if __name__ == "__main__":
  main()
