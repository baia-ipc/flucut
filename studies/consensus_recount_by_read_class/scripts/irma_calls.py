"""Calling a consensus base from allele counts, with the rules of IRMA's
amended consensus: N below `min_support` reads agreeing with the majority
base; an IUPAC code for the majority base and each minority allele that
IRMA called as a variant (its `-variants.txt`) at or above `min_ambig` of
the reads. As in IRMA's tables, the reads with a deletion at the position
count in the total."""
from collections import Counter

IUPAC = {frozenset("A"): "A", frozenset("C"): "C", frozenset("G"): "G",
         frozenset("T"): "T", frozenset("AG"): "R", frozenset("CT"): "Y",
         frozenset("CG"): "S", frozenset("AT"): "W", frozenset("GT"): "K",
         frozenset("AC"): "M", frozenset("CGT"): "B", frozenset("AGT"): "D",
         frozenset("ACT"): "H", frozenset("ACG"): "V",
         frozenset("ACGT"): "N"}


def amended_call(counts: Counter, min_support: int, min_ambig: float,
                 callable_alleles: set[str] | None = None) -> str:
  """The amended consensus base of counts of A, C, G, T and '-'.
  `callable_alleles`: the minority alleles that may give an ambiguity
  code (all four bases if None). '-' when most reads have a deletion."""
  total = sum(counts[b] for b in "ACGT-")
  if total == 0:
    return "N"
  top = max("ACGT-", key=lambda b: (counts[b], -ord(b)))
  if top == "-":
    return "-"
  if counts[top] < min_support:
    return "N"
  allowed = set("ACGT") if callable_alleles is None else \
      set(callable_alleles) & set("ACGT")
  kept = frozenset({top} | {b for b in allowed
                            if counts[b] / total >= min_ambig})
  return IUPAC[kept]


def majority(counts: Counter) -> tuple[str, float, int]:
  """Most frequent of A, C, G, T (alphabetical on a tie), its share and
  the number of reads with one of the four."""
  total = sum(counts[b] for b in "ACGT")
  if total == 0:
    return "", 0.0, 0
  best = max("ACGT", key=lambda b: (counts[b], -ord(b)))
  return best, counts[best] / total, total


def share_of(counts: Counter, code: str) -> float:
  """Share of the reads carrying a base of the IUPAC code `code`."""
  bases = next((set(k) for k, v in IUPAC.items() if v == code), set())
  total = sum(counts[b] for b in "ACGT")
  if total == 0 or not bases:
    return float("nan")
  return sum(counts[b] for b in bases) / total
