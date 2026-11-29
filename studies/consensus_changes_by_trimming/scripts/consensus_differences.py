"""Positions where the IRMA consensus of trimmed reads differs from that of
the untrimmed reads.

For each run, segment and arm, the majority consensus of IRMA
(irma_<arm>/A_<gene>.fasta) is aligned to the consensus of
the untrimmed reads (irma_before_after.arms: one gap for a deletion, N and
IUPAC codes compatible with the base they face); every position at which
an arm's consensus differs from the untrimmed consensus is written, with
the base of each consensus, the base of the closest record of the isolate
(coding sequences) and, for the coding segments, the residue. Positions are
those of the untrimmed consensus, which are those of the record when
the record was made from the untrimmed reads: a consensus whose
alignment to the record has an insertion or a deletion is reported on
standard error.

Usage: python3 consensus_differences.py > consensus_differences.tsv
"""

import glob
import os
import sys

import edlib

import trimmed_runs as tr
from irma_before_after.arms import compare_arms
from Bio import SeqIO
from studylib.sequences import first_sequence


def best_record(seq, records):
  """The isolate record (accession, sequence) closest to a consensus."""
  best = min(records, key=lambda r: edlib.align(seq, r[1])["editDistance"])
  return best


def collinear(cons, record):
  """Whether a consensus aligns end to end to the record without an
  insertion or a deletion (its positions are then those of the
  record)."""
  res = edlib.align(cons, record, task="path")
  return len(cons) == len(record) and set(res["cigar"] or "") <= \
      set("0123456789=X")


def differences(cons, ref):
  """The differences of a consensus from ref, as (position, type, ref base,
  consensus base) with 1-based positions: sub, del (base missing from the
  consensus), ins (extra consensus bases, reported after position). The
  bases at the ends only one has are listed too (arms.compare_arms)."""
  kinds = {"substitution": "sub", "deletion": "del", "insertion": "ins"}
  _, diffs = compare_arms(ref, cons, ends_as_differences=True)
  return [(pos, kinds[kind], base_ref, base) for pos, base_ref, base, kind
          in diffs]


def residue(ref, pos):
  """(residue number, codon position) of 0-based pos if ref is a coding
  sequence from the first base (starts with ATG, whole codons), else None."""
  if len(ref) % 3 or not ref.startswith("ATG"):
    return None
  return pos // 3 + 1, pos % 3 + 1


def main():
  print("\t".join(["run", "segment", "record", "position", "type",
                   "residue", "codon_position", "record_base",
                   "untrimmed_base", "trimmed_base", "tools_differing",
                   "tools_total"]))
  for run in tr.runs():
    d = tr.run_dir(run)
    isolate = [(r.id, str(r.seq).upper())
               for r in SeqIO.parse(tr.isolate_fasta(run), "fasta")]
    for f in sorted(glob.glob(f"{d}/irma_{tr.UNTRIMMED}/A_*.fasta")):
      seg = os.path.basename(f)[2:-6]
      untr = first_sequence(f)
      acc, ref = best_record(untr, isolate)
      if not collinear(untr, ref):
        print(f"{run} {seg}: the untrimmed consensus is not collinear "
              f"with {acc}: positions are those of the consensus",
              file=sys.stderr)
      # the differences of every consensus from the untrimmed one
      per_tool = {}
      for t in tr.arms():
        g = f"{d}/irma_{t}/A_{seg}.fasta"
        if os.path.exists(g):
          per_tool[t] = differences(first_sequence(g), untr)
      events = sorted({(p, ty, rb, cb) for dl in per_tool.values()
                       for p, ty, rb, cb in dl})
      for p, ty, rb, cb in events:
        n = sum((p, ty, rb, cb) in dl for dl in per_tool.values())
        row = [run, seg, acc, p, ty, "NA", "NA", ref[p - 1], rb, cb, n,
               len(per_tool)]
        row[5:7] = residue(ref, p - 1) or ("NA", "NA")
        print("\t".join(map(str, row)))


if __name__ == "__main__":
  sys.exit(main())
