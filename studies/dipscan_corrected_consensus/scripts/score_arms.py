#!/usr/bin/env python3
"""Score the consensus of every arm of every sample against the truth.

Usage:
  score_arms.py <genomes.tsv> [<jobs>]
After the arms have run. All arms of a sample are scored on the columns
the arm irma_before reaches (scoring.py), and the other arms are cut to the
part that aligns with its consensus. <genomes.tsv> describes the genomes the samples
were simulated from (genome, segment, segment_number, deletion,
substitutions: see datasets/simulated_illumina_deletions/README.md);
<genome>.full.fasta beside it is the truth.

Writes, in results/tables/:
  scores.tsv     one line per sample and arm: the columns of the segment
                 with the deletion by outcome, errors, N, whether the
                 consensus carries the deletion (scoring.py)
  positions.tsv  one line per sample, arm and DI-specific substitution:
                 what the consensus has there
"""

import csv
import os
import sys
from multiprocessing import Pool

import pandas as pd

from alignment import trim_to
from fasta_io import by_gene, read_fasta
from layout import ARMS, band, consensus_path, samples, tables_dir
from scoring import score_segment, span

SCORE_COLUMNS = [
    "sample", "genome", "mixture", "band", "arm", "assembled", "columns",
    "outside_span",
    "full_base", "other_base", "deleted", "inserted", "n",
    "mixed_with_full", "mixed_without_full", "not_reached", "errors",
    "junction_errors", "deletion_columns_gone", "carries_deletion"]
POSITION_COLUMNS = ["sample", "genome", "mixture", "band", "arm",
                    "position", "full_base", "di_base", "outcome"]


def stretch(text):
  a, b = text.split("-")
  return int(a), int(b)


def substitutions(text, mixture):
  """The DI-specific substitutions (none without reads of the deletion
  genome)."""
  if int(mixture) == 0:
    return []
  out = []
  for item in filter(None, text.split(";")):
    p, ab = item.split(":")
    out.append((int(p), ab[0], ab[2]))
  return out


def truth_segment(folder, genome, number):
  for name, seq in read_fasta(f"{folder}/{genome}.full.fasta"):
    if name.endswith(f"segment {number}"):
      return seq
  raise KeyError((genome, number))


def consensus_segment(arm, sample, gene):
  path = consensus_path(arm, sample)
  return by_gene(read_fasta(path)).get(gene) if os.path.exists(path) \
      else None


def score_sample(args):
  s, g, folder = args
  truth = truth_segment(folder, s["genome"], g["segment_number"])
  deletion = stretch(g["deletion"])
  subs = substitutions(g["substitutions"], s["mixture"])
  lines, positions = [], []
  key = {"sample": s["sample"], "genome": s["genome"],
         "mixture": int(s["mixture"]), "band": band(s["mixture"])}
  first = consensus_segment("irma_before", s["sample"], g["segment"])
  columns_span = span(first, truth)
  for arm in ARMS:
    cons = consensus_segment(arm, s["sample"], g["segment"])
    if arm != "irma_before" and first and cons and cons.strip("N-"):
      cons = trim_to(first, cons)
    out, at = score_segment(cons, truth, deletion, subs, columns_span)
    lines.append({**key, "arm": arm, **out})
    for p, full, di in subs:
      positions.append({**key, "arm": arm, "position": p,
                        "full_base": full, "di_base": di,
                        "outcome": at[p]})
  return lines, positions


def main():
  if len(sys.argv) not in (2, 3):
    sys.exit(__doc__)
  genomes_tsv = sys.argv[1]
  jobs = int(sys.argv[2]) if len(sys.argv) > 2 else 4
  folder = os.path.dirname(os.path.abspath(genomes_tsv))
  with open(genomes_tsv) as f:
    genomes = {g["genome"]: g for g in csv.DictReader(f, delimiter="\t")}
  work = [(s, genomes[s["genome"]], folder) for s in samples()]
  with Pool(jobs) as pool:
    parts = pool.map(score_sample, work)
  scores = pd.DataFrame([x for lines, _ in parts for x in lines])
  scores = scores.reindex(columns=SCORE_COLUMNS).sort_values(
      ["sample", "arm"])
  positions = pd.DataFrame([x for _, pos in parts for x in pos],
                           columns=POSITION_COLUMNS)
  positions = positions.sort_values(["sample", "arm", "position"])
  os.makedirs(tables_dir(), exist_ok=True)
  scores.to_csv(f"{tables_dir()}/scores.tsv", sep="\t", index=False)
  positions.to_csv(f"{tables_dir()}/positions.tsv", sep="\t", index=False)
  print(f"{len(work)} samples scored")


if __name__ == "__main__":
  main()
