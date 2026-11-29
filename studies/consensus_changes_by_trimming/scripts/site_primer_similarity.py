"""How close the consensus at each examined position is to the left
(Uni12) primer.

For each examined position (results/consensus_differences.tsv; no
sequence is written): the better of the forms of the primer (the
resource left_primer of the dataset) is aligned end to end to the 80
bases of the consensus around the position, in the untrimmed consensus
and in the consensus of the trimmed reads (the arm of the setting
trimmed_arm). Written:

  errors_untrimmed, errors_trimmed  edit distance of the best match of
                                    the primer in the 80 bases
  primer_index                      base of the primer aligned to the
                                    position in the untrimmed match
                                    (1 = first base; NA if none: the
                                    position is not under the primer)
  untrimmed_is_primer, trimmed_is_primer
                                    whether the consensus base at the
                                    position is the base of the primer
                                    at that index (yes; no; both when the
                                    two forms of the primer differ there)

Usage: python3 site_primer_similarity.py results/consensus_differences.tsv
"""

import csv
import sys

import edlib

import trimmed_runs as tr
from studylib.sequences import first_sequence

FLANK = 40


def trimmed_position(untr, trimmed, p):
  """0-based position of the trimmed consensus aligned to position p of
  the untrimmed one (None if p is deleted in it)."""
  res = edlib.align(trimmed, untr, task="path")
  aln = edlib.getNiceAlignment(res, trimmed, untr)
  i = j = 0
  for a, b in zip(aln["query_aligned"], aln["target_aligned"]):
    if b != "-":
      if i == p:
        return j if a != "-" else None
      i += 1
    if a != "-":
      j += 1
  return None


def best_match(cons, p, prim):
  """(errors, form, primer base index at p or None) of the best match of
  either form of the primer in the 80 bases around p."""
  lo = max(0, p - FLANK)
  region = cons[lo:p + FLANK]
  best = None
  for form, seq in prim.items():
    r = edlib.align(seq, region, mode="HW", task="path")
    if best is None or r["editDistance"] < best[0]:
      best = (r["editDistance"], form, r, seq)
  errors, form, r, seq = best
  aln = edlib.getNiceAlignment(r, seq, region)
  t, q, index = r["locations"][0][0], 0, None
  for a, b in zip(aln["query_aligned"], aln["target_aligned"]):
    q += a != "-"
    if b != "-":
      if lo + t == p and a != "-":
        index = q
      t += 1
  return errors, form, index


def is_primer(base, index, prim):
  if index is None:
    return "NA"
  same = {s[index - 1] for s in prim.values()}
  if len(same) > 1:
    return "both" if base in same else "no"
  return "yes" if base in same else "no"


def main():
  print("\t".join(["run", "segment", "position", "errors_untrimmed",
                   "errors_trimmed", "primer_index", "untrimmed_is_primer",
                   "trimmed_is_primer"]))
  trimmed = tr.setting("trimmed_arm")
  for e in csv.DictReader(open(sys.argv[1]), delimiter="\t"):
    if e["type"] == "ins":
      continue
    run, seg, p = e["run"], e["segment"], int(e["position"]) - 1
    d, prim = tr.run_dir(run), tr.left_primer()
    untr = first_sequence(f"{d}/irma_{tr.UNTRIMMED}/A_{seg}.fasta")
    trim = first_sequence(f"{d}/irma_{trimmed}/A_{seg}.fasta")
    q = trimmed_position(untr, trim, p)
    eu, _, index = best_match(untr, p, prim)
    et = best_match(trim, q, prim)[0] if q is not None else "NA"
    tb = trim[q] if q is not None else "-"
    print("\t".join(map(str, [run, seg, p + 1, eu, et,
                              index if index else "NA",
                              is_primer(untr[p], index, prim),
                              is_primer(tb, index, prim)])))


if __name__ == "__main__":
  sys.exit(main())
