#!/usr/bin/env python3
"""What the records without the fusion peptide carry in its place.

The scan reports the records of the panels in which flucut finds no
fusion peptide, and so reads no cleavage site. This step looks at those
records and says why: whether the peptide is there in a spelling the
pattern does not cover, whether the record is too short to reach HA2, or
whether its sequence carries ambiguity codes no codon can be read from.

The answer decides whether a second anchor is worth having: a pattern
which is absent is a question of coverage, and one which is found in more
than one place would be a question of uniqueness.

Usage:
    anchor_misses.py <panels.tsv> <results dir>
"""

import os
import sys

from studylib.tables import read_tsv, write_tsv

# the peptide flucut looks for, as a pattern: a dot matches any residue
PATTERN = "G..GAIAG"
NO_PEPTIDE = "the fusion peptide is not in it"
# the substitution that marks an amplicon begun at the internal priming
# site: a lysine spelled AAA at the sixth position of the peptide
PRIMING = "6I>K:AAA"

CODONS = {}
for _i, _first in enumerate("TCAG"):
  for _j, _second in enumerate("TCAG"):
    for _k, _third in enumerate("TCAG"):
      CODONS[_first + _second + _third] = (
          "FFLLSSSSYY**CC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAA"
          "DDEEGGGG")[_i * 16 + _j * 4 + _k]


def translate(seq: str) -> str:
  return "".join(CODONS.get(seq[i:i + 3], "X")
                 for i in range(0, len(seq) - len(seq) % 3, 3))


def best_near_match(aa: str) -> tuple:
  """The place in <aa> nearest to the pattern, and how many of its fixed
  positions differ there."""
  best = (len(PATTERN) + 1, -1, "")
  for i in range(len(aa) - len(PATTERN) + 1):
    window = aa[i:i + len(PATTERN)]
    wrong = sum(1 for k, p in enumerate(PATTERN)
                if p != "." and p != window[k])
    if wrong < best[0]:
      best = (wrong, i, window)
  return best


def differences(window: str, seq: str, frame: int, start: int) -> str:
  """Where the nearest window departs from the pattern, and the codon it
  is spelled with.

  The codon matters: lysine is AAA or AAG, and a lysine read where the
  peptide has isoleucine is the mark of an amplicon which began at the
  internal priming site, whose primer carries AAA. A substitution of the
  virus itself has no reason to prefer one spelling.
  """
  out = []
  for k, p in enumerate(PATTERN):
    if p == "." or p == window[k]:
      continue
    at = frame + 3 * (start + k)
    out.append(f"{k + 1}{p}>{window[k]}:{seq[at:at + 3]}")
  return " ".join(out)


def records_of(path: str):
  name, parts = None, []
  with open(path) as f:
    for line in f:
      if line.startswith(">"):
        if name:
          yield name, "".join(parts)
        name, parts = line[1:].split()[0], []
      else:
        parts.append(line.strip().upper())
  if name:
    yield name, "".join(parts)


def reason(window: str, differs: str, wrong: int) -> str:
  if "X" in window:
    return "ambiguity codes in the sequence"
  if PRIMING in differs:
    return "lysine from AAA where the peptide has isoleucine"
  if wrong <= 2:
    return "another spelling of the peptide"
  return "no fusion peptide in the record"


def nearest(seq: str) -> tuple:
  """The window of the record nearest to the pattern, over the three
  frames."""
  best = (len(PATTERN) + 1, -1, "", 0)
  for frame in range(3):
    wrong, start, window = best_near_match(translate(seq[frame:]))
    if wrong < best[0]:
      best = (wrong, start, window, frame)
  return best


def main() -> None:
  panels_tsv, results = sys.argv[1:3]
  paths = {}
  with open(panels_tsv) as f:
    for line in f:
      name, path = line.rstrip("\n").split("\t")
      paths[name] = path

  missing = {}
  for row in read_tsv(os.path.join(results, "anchor_records.tsv")):
    if row["why_no_site"] == NO_PEPTIDE:
      missing.setdefault(row["panel"], set()).add(row["record"])
  if not missing:
    print("no record without the fusion peptide")
    return

  rows = []
  for panel in sorted(missing):
    wanted = missing[panel]
    for name, seq in records_of(paths[panel]):
      if name not in wanted:
        continue
      wrong, start, window, frame = nearest(seq)
      differs = differences(window, seq, frame, start)
      rows.append({
          "panel": panel, "record": name, "length": len(seq),
          "ambiguous_bases": sum(1 for c in seq if c not in "ACGT"),
          "nearest_window": window,
          "positions_differing": wrong,
          "differences": differs,
          "reason": reason(window, differs, wrong)})
  rows.sort(key=lambda r: (r["panel"], r["record"]))
  write_tsv(os.path.join(results, "anchor_misses.tsv"), rows)

  by_reason = {}
  for row in rows:
    by_reason[row["reason"]] = by_reason.get(row["reason"], 0) + 1
  for why in sorted(by_reason):
    print(f"{by_reason[why]:3d}  {why}")
  windows = {}
  for row in rows:
    windows[row["nearest_window"]] = \
        windows.get(row["nearest_window"], 0) + 1
  print("nearest windows: " + ", ".join(
      f"{w} ({n})" for w, n in sorted(windows.items(),
                                      key=lambda kv: (-kv[1], kv[0]))))


if __name__ == "__main__":
  main()
