"""Calls on a pileup column and the fit of a primer to the template at a
priming site."""

import collections
import json

MIN_AMBIG = 0.20      # a base this share of the column is part of the call
IUPAC_BASES = {"A": "A", "C": "C", "G": "G", "T": "T", "R": "AG", "Y": "CT"}
CODE = {frozenset(v): k for k, v in {
  "A": "A", "C": "C", "G": "G", "T": "T", "R": "AG", "Y": "CT", "S": "CG",
  "W": "AT", "K": "GT", "M": "AC", "B": "CGT", "D": "AGT", "H": "ACT",
  "V": "ACG", "N": "ACGT"}.items()}


def irma_call(counts: collections.Counter) -> str:
  """The call IRMA makes on a column: the base, the ambiguity code of the
  bases with at least MIN_AMBIG of the called bases, or a deletion."""
  if not sum(counts.values()):
    return ""
  top = counts.most_common(1)[0][0]
  if top == "-":
    return "-"
  bases = {b: n for b, n in counts.items() if b in "ACGT"}
  total = sum(bases.values())
  if total == 0:
    return "-"
  kept = frozenset(b for b, n in bases.items() if n / total >= MIN_AMBIG)
  return CODE[kept] if kept else top


def primers_of(summary_path: str) -> dict:
  """The primers the classifier searched, by the number in their name
  (Uni12 -> "12"): {number: sequence 5'->3'}."""
  with open(summary_path) as f:
    primers = json.load(f)["settings"]["primers"]
  return {p["name"].removeprefix("Uni"): p["sequence"] for p in primers}


def mismatch_profile(primer: str, template: str) -> dict:
  """The primer against the template (both 5'->3' of the primer): the
  mismatches in all, in each half and in the last four bases."""
  empty = {"mm_total": None, "mm_5p_half": None, "mm_3p_half": None,
           "mm_last4_3p": None}
  if not primer or len(template) != len(primer):
    return empty
  mid = len(primer) // 2
  mm = [0 if t in IUPAC_BASES.get(p, p) else 1
        for p, t in zip(primer, template)]
  return {"mm_total": sum(mm), "mm_5p_half": sum(mm[:mid]),
          "mm_3p_half": sum(mm[mid:]), "mm_last4_3p": sum(mm[-4:])}
