#!/usr/bin/env python3
"""The main open reading frame of every segment in the consensus of each
arm (A, B, C, D, and E, the consensus of C corrected by read class, in
its variants E and E-all): does it reach its full length, or end early
at a stop codon (a premature stop or the result of a frameshift)?

Usage:
  check_orfs.py [--jobs <n>]
After the arms have run.

The amended consensus of each segment (the one a lab would submit) is
translated from the ATG that gives the longest reading frame among those
in its first 100 nt (PB2, PB1, PA, HA, NP, NA, M1, NS1); N gives X, which
is not a stop. Each protein is compared with the usual length of that
protein, the most frequent one for the same IRMA reference over all arms
and samples:
  full       within 10 amino acids of the usual length
  stop       ends at a stop codon more than 10 amino acids early
  open       reaches the end of the consensus without a stop, more than
             10 amino acids early (the consensus ends early)
  no start   no ATG in the first 100 nt

Writes results/tables/orfs.tsv: sample_id, gene, arm, reference,
length_nt, start, protein_aa, usual_aa, ends (stop or open), state, and
for a stop the number of N in the consensus before it.
"""

import csv
import os
import sys
from collections import Counter
from multiprocessing import Pool


import layout as arms  # noqa: E402
from irma_arms import GENES, IrmaRun  # noqa: E402

START_WINDOW = 100
SLACK_AA = 10
CODE = {a + b + c: aa for (a, b, c), aa in zip(
    ((x, y, z) for x in "TCAG" for y in "TCAG" for z in "TCAG"),
    "FFLLSSSSYY**CC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG")}


def translate(seq, start):
  """The protein from start to the first stop, and whether a stop ends
  it (False: the sequence ends first)."""
  aa = []
  for i in range(start, len(seq) - 2, 3):
    a = CODE.get(seq[i:i + 3], "X")
    if a == "*":
      return "".join(aa), True
    aa.append(a)
  return "".join(aa), False


def main_orf(seq):
  best = None
  for i in range(min(START_WINDOW, len(seq) - 2)):
    if seq[i:i + 3] == "ATG":
      prot, stop = translate(seq, i)
      if best is None or len(prot) > len(best[1]):
        best = (i, prot, stop)
  return best


ARMS = {"a": "A", "b": "B", "c": "C", "d": "D", "e": "E", "e-all": "E-all"}


def run_of(arm, sid, row):
  if arm == "a":
    return IrmaRun(row["irma_a"])
  if arm.startswith("e"):
    return IrmaRun(arms.corrected_dir(sid, "all" if arm == "e-all"
                                      else "full"))
  return IrmaRun(arms.irma_dir(arm, sid))


def check_sample(row):
  sid = row["sample_id"]
  out = []
  for arm in ARMS:
    run = run_of(arm, sid, row)
    if not os.path.isdir(run.path):
      continue
    for n, gene in GENES.items():
      seq = (run.amended(n) or "").upper().replace("-", "")
      if not seq:
        continue
      line = {"sample_id": sid, "gene": gene, "arm": ARMS[arm],
              "reference": run.segment_name(n), "length_nt": len(seq)}
      orf = main_orf(seq)
      if orf is None:
        line["state"] = "no start"
      else:
        start, prot, stop = orf
        line.update(start=start + 1, protein_aa=len(prot),
                    ends="stop" if stop else "open",
                    n_before_end=seq[:start + 3 * len(prot)].count(
                        "N"))
      out.append(line)
  return out


def classify(lines):
  usual = {}
  for ref in {x["reference"] for x in lines}:
    c = Counter(x["protein_aa"] for x in lines
                if x["reference"] == ref and "protein_aa" in x)
    if c:
      usual[ref] = c.most_common(1)[0][0]
  for x in lines:
    if "protein_aa" not in x:
      continue
    x["usual_aa"] = usual[x["reference"]]
    if x["protein_aa"] >= x["usual_aa"] - SLACK_AA:
      x["state"] = "full"
    else:
      x["state"] = x["ends"]


def main():
  jobs = int(sys.argv[2]) if sys.argv[1:2] == ["--jobs"] else 8
  rows = arms.samples()
  out = f"{arms.tables_dir()}/orfs.tsv"
  with Pool(jobs) as pool:
    lines = [x for part in pool.map(check_sample, rows) for x in part]
  classify(lines)
  fields = ["sample_id", "gene", "arm", "reference", "length_nt", "start",
            "protein_aa", "usual_aa", "ends", "state", "n_before_end"]
  os.makedirs(os.path.dirname(out), exist_ok=True)
  with open(out, "w", newline="") as f:
    w = csv.DictWriter(f, fields, delimiter="\t", restval="")
    w.writeheader()
    w.writerows(lines)
  states = Counter((x["arm"], x["state"]) for x in lines)
  print(f"{out}: {len(lines)} segments")
  for arm in ARMS.values():
    print(arm, {s: n for (a, s), n in sorted(states.items()) if a == arm})


if __name__ == "__main__":
  main()
