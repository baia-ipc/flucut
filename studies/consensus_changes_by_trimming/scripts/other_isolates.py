"""The base at each examined position in the other genomes at hand.

The consensus of the trimmed reads (the arm of the setting trimmed_arm)
of the segment is aligned to the same segment of the isolates of the
other runs of the dataset and, if the dataset has one, to the complete
genome of its resource complete_genome; the base aligned to the examined
position is written for each, next to the base of the untrimmed and the
trimmed consensus. A "-" is a deletion in the alignment; NA: the
dataset has no complete genome, or no other isolate. Only runs whose
records are those of the isolate count as isolates: a run whose sample
column `records` is `consensus` (the records are its own consensus) is
neither compared nor used.

Usage: python3 other_isolates.py results/consensus_differences.tsv
"""

import csv
import re
import sys

import edlib

import trimmed_runs as tr
from site_primer_similarity import trimmed_position
from Bio import SeqIO
from studylib.sequences import first_sequence


def segment(header):
  m = re.search(r"segment (\d)", header)
  return int(m.group(1))


def base_in(other, record, p):
  """The base of `other` aligned to position p (1-based) of `record`."""
  res = edlib.align(record, other, mode="HW", task="path")
  aln = edlib.getNiceAlignment(res, record, other)
  i = 0
  for a, b in zip(aln["query_aligned"], aln["target_aligned"]):
    if a != "-":
      i += 1
    if i == p and a != "-":
      return b
  return "NA"


def has_isolate(run):
  """Whether the run's records are those of its isolate, not its own
  consensus."""
  return tr.sample_value(run, "records", "isolate") != "consensus"


def main():
  genomes = {}
  for run in filter(has_isolate, tr.runs()):
    genomes[run] = {segment(r.description): (r.id, str(r.seq).upper())
                    for r in SeqIO.parse(tr.isolate_fasta(run), "fasta")}
  complete = tr.optional_resource("complete_genome")
  ref = {segment(r.description): (r.id, str(r.seq).upper())
         for r in SeqIO.parse(complete, "fasta")} if complete else {}
  trimmed = tr.setting("trimmed_arm")
  print("\t".join(["run", "segment", "position", "record_base",
                   "untrimmed_base", "trimmed_base"]
                  + [f"other_isolate_{k}" for k in range(1, len(genomes))]
                  + ["complete_genome", "isolates_equal_trimmed",
                     "reference_equal_trimmed"]))
  for e in csv.DictReader(open(sys.argv[1]), delimiter="\t"):
    if e["type"] != "sub":
      continue
    run, p = e["run"], int(e["position"])
    if run not in genomes:
      continue
    seg = next(s for s, (a, _) in genomes[run].items()
               if a == e["record"])
    untr = first_sequence(tr.irma_fasta(run, tr.UNTRIMMED, e["segment"]))
    trim = first_sequence(tr.irma_fasta(run, trimmed, e["segment"]))
    at = trimmed_position(untr, trim, p - 1)
    t = e["trimmed_base"]
    if at is None:     # the position is deleted in the trimmed consensus
      others = ["NA" for r in genomes if r != run]
      qb, ok1 = "NA", "NA"
    else:
      q = at + 1
      others = [base_in(genomes[r][seg][1], trim, q)
                for r in genomes if r != run]
      qb = base_in(ref[seg][1], trim, q) if seg in ref else "NA"
      ok1 = "NA" if not others else \
          "yes" if all(b == t for b in others) else "no"
    ok2 = "NA" if qb == "NA" else "yes" if qb == t else "no"
    print("\t".join(map(str, [run, e["segment"], p, e["record_base"],
                              e["untrimmed_base"], e["trimmed_base"],
                              *others, qb, ok1, ok2])))


if __name__ == "__main__":
  sys.exit(main())
