# (c) 2026 Giorgio Gonnella
"""How a changed position is named in the table of sites: the residue it
lies in, the residue of the template and the residue the untrimmed
consensus reads.

A site is `<template residue><number><residue read>`: the residue of the
trimmed consensus (the template, where the change is an artefact of the
primer) before the number, the residue of the untrimmed consensus (the one
the primer writes) after it: HA I351K, PA C489S, PB1 K586K when the codon
changes but the residue does not. A mixture is written as it is called
(E/K); where the trimmed call is unreadable (N) the template residue is
unknown and written ?.
"""

KINDS = {"substitution": "substitution", "indel": "indel",
         "ambiguity_gone": "ambiguity to base",
         "ambiguity_appeared": "base to ambiguity",
         "ambiguity_changed": "ambiguity to ambiguity"}
COLUMNS = list(KINDS.values())


def kind_column(row: dict) -> str:
  """The column of the table of a change. N counts as an ambiguity code: a
  base that becomes N is a base to ambiguity, a code that becomes N an
  ambiguity to ambiguity."""
  if row["kind"] == "support_lost":
    return KINDS["ambiguity_appeared" if row["before"] in "ACGT"
                 else "ambiguity_changed"]
  return KINDS[row["kind"]]


def template_residue(aa_before: str, aa_after: str) -> str:
  """The residue of the trimmed consensus if it is one residue, else ?."""
  if len(aa_after) == 1 and aa_after not in "X*-":
    return aa_after
  return "?"


def site(row: dict) -> str:
  """The name of the site of a change of the table of changes."""
  if not row["residue"]:
    return f"{row['gene']} outside the protein"
  return (f"{row['gene']} {template_residue(row['aa_before'], row['aa_after'])}"
          f"{row['residue']}{row['aa_before']}")


def site_order(row: dict) -> tuple:
  """Genes in the order of the segments, then the residue number."""
  digits = "".join(c for c in str(row["residue"]) if c.isdigit())
  return (int(row["segment"]), int(digits) if digits else 0,
          str(row["residue"]))


def codon_change(row: dict) -> str:
  """The codon change and the residue change of a row, untrimmed to
  trimmed: AAA→ATA (K→I)."""
  if not row["codon_before"]:
    return f"{row['before']}→{row['after']}"
  return (f"{row['codon_before']}→{row['codon_after']} "
          f"({row['aa_before']}→{row['aa_after']})")
