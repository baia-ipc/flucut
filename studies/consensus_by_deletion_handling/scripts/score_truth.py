#!/usr/bin/env python3
"""Score the consensus of every arm of every sample against the truth, on
simulated samples whose full genome is known.

Usage:
  score_truth.py <genomes.tsv> [<jobs>]
After the arms and the correction have run. <genomes.tsv> describes each
genome the samples were simulated from (genome, segment_number,
deletion, second_deletion, substitutions: see the dataset's README);
<genome>.full.fasta beside it is the truth. Each sample names its
genome, mixture (% of the reads from the DI genome) and variant (none,
di or di2: the DI genome with a second, short deletion).

Writes, in results/tables/:
  scores.tsv     one line per sample and arm (scoring.py): the
                 columns of the truth by outcome, inserted bases, errors
                 (another base, a deleted or inserted base, a mixed-base
                 code without the full base) and those inside the deleted
                 stretch near its ends, N, the second deletion carried
                 into the consensus or not, the reading frame
  positions.tsv  one line per sample, arm and DI-specific substitution:
                 what the consensus has there
  summary.tsv    by arm, the mixtures in three bands (0%, 10-40%,
                 50-90%) and the DI genome (with a second deletion or
                 not): sums and medians of the above, and the share of
                 the DI-specific substitutions corrected (full base),
                 masked (N), given as a mixed-base code, or kept (DI
                 base)
"""

import csv
import os
import sys
from multiprocessing import Pool

import pandas as pd

from layout import samples, sample_dir, tables_dir  # noqa: E402
from scoring import score  # noqa: E402

ARMS = ["A", "B", "C", "D", "E", "E-all"]
SCORE_COLUMNS = ["sample", "genome", "mixture", "variant", "arm", "assembled",
                 "columns", "full_base", "other_base", "deleted",
                 "inserted", "n", "mixed_with_full", "mixed_without_full",
                 "not_reached", "errors", "junction_errors", "frame",
                 "protein_aa", "second_deletion_in_consensus"]


def read_fasta(path):
  out, name = {}, None
  with open(path) as f:
    for line in f:
      line = line.strip()
      if line.startswith(">"):
        name = line[1:]
        out[name] = []
      else:
        out[name].append(line)
  return {k: "".join(v) for k, v in out.items()}


def stretch(text):
  a, b = text.split("-")
  return int(a), int(b)


def score_sample(args):
  s, g, folder = args
  number = int(g["segment_number"])
  genome = read_fasta(f"{folder}/{g['genome']}.full.fasta")
  truth = next(v for k, v in genome.items()
               if k.endswith(f"segment {number}"))
  subs = []
  if s["variant"] != "none":
    for item in filter(None, g["substitutions"].split(";")):
      p, ab = item.split(":")
      subs.append((int(p), ab[0], ab[2]))
  second = stretch(g["second_deletion"]) if s["variant"] == "di2" else None
  lines, pos = [], []
  for arm in ARMS:
    d = (s[f"irma_{arm.lower()}"] if arm in "ABCD"
         else f"{sample_dir(s['sample'])}/irma_{arm}")
    out, at = score(d, number, truth, stretch(g["deletion"]), second,
                    subs)
    lines.append({"sample": s["sample"], "genome": s["genome"],
                  "mixture": int(s["mixture"]), "variant": s["variant"],
                  "arm": arm, **out})
    for (p, a, b) in subs:
      pos.append({"sample": s["sample"], "genome": s["genome"],
                  "mixture": int(s["mixture"]),
                  "variant": s["variant"], "arm": arm, "position": p,
                  "full_base": a, "di_base": b, "outcome": at[p]})
  return lines, pos


def band(m):
  return "0%" if m == 0 else "10-40%" if m < 50 else "50-90%"


def summarise(t, p):
  rows = []
  t = t.assign(band=t.mixture.map(band))
  p = p.assign(band=p.mixture.map(band))
  for key, g in t.groupby(["arm", "band", "variant"], sort=True):
    q = p[(p.arm == key[0]) & (p.band == key[1]) & (p.variant == key[2])]
    n = len(q)

    def share(*outcomes):
      return round(q.outcome.isin(outcomes).sum() / n, 4) if n else ""
    row = dict(zip(["arm", "mixtures", "variant"], key))
    row.update({
        "samples": len(g), "assembled": int(g.assembled.sum()),
        "errors": int(g.errors.sum()),
        "median_errors": g.errors.median(),
        "junction_errors": int(g.junction_errors.sum()),
        "other_base": int(g.other_base.sum()),
        "deleted": int(g.deleted.sum()), "inserted": int(g.inserted.sum()),
        "n": int(g.n.sum()), "median_n": g.n.median(),
        "frames_full": int((g.frame == "full").sum()),
        "frames_broken": int(g.frame.isin(["stop", "open"]).sum()),
        "second_deletion_in_consensus": (
            int(g.second_deletion_in_consensus.fillna(False).sum())
            if key[2] == "di2" else ""),
        "di_substitutions": n,
        "corrected": share("full base"), "masked": share("N"),
        "mixed": share("mixed with the full base",
                       "mixed without the full base"),
        "kept": share("DI base"),
        "corrected_or_masked": share("full base", "N")})
    rows.append(row)
  return pd.DataFrame(rows)


def main():
  if len(sys.argv) not in (2, 3):
    sys.exit(__doc__)
  genomes_tsv = sys.argv[1]
  jobs = int(sys.argv[2]) if len(sys.argv) > 2 else 8
  folder = os.path.dirname(os.path.abspath(genomes_tsv))
  with open(genomes_tsv) as f:
    genomes = {g["genome"]: g for g in csv.DictReader(f, delimiter="\t")}
  work = [({**s, "sample": s["sample_id"]}, genomes[s["genome"]], folder)
          for s in samples()]
  with Pool(jobs) as pool:
    parts = pool.map(score_sample, work)
  t = pd.DataFrame([x for a, _ in parts for x in a]).sort_values(
      ["sample", "arm"])
  # the same columns, in the same order, whatever the samples
  t = t.reindex(columns=SCORE_COLUMNS)
  p = pd.DataFrame([x for _, b in parts for x in b])
  if len(p):
    p = p.sort_values(["sample", "arm", "position"])
  else:
    p = pd.DataFrame(columns=["sample", "genome", "mixture", "variant",
                              "arm", "position", "full_base", "di_base",
                              "outcome"])
  out = tables_dir()
  os.makedirs(out, exist_ok=True)
  t.to_csv(f"{out}/scores.tsv", sep="\t", index=False)
  p.to_csv(f"{out}/positions.tsv", sep="\t", index=False)
  s = summarise(t, p)
  s.to_csv(f"{out}/scores_summary.tsv", sep="\t", index=False)
  print(f"{len(work)} samples scored")
  print(s.to_string(index=False))


if __name__ == "__main__":
  main()
