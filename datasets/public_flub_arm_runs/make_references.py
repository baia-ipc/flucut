#!/usr/bin/env python3
# (c) 2026 Giorgio Gonnella
"""Write the influenza B records of flucut's built-in reference set
(references/flucut_builtin_references/flu-ab-references-v5-v1.fasta) to
references/flucut_builtin_references/flu-b-references-v5-v1.fasta, the set
choose-references picks the references of the influenza B runs from (it
leaves influenza B records out of a set that also has influenza A ones).
Run from the root of the data tree."""

SOURCE = "references/flucut_builtin_references/flu-ab-references-v5-v1.fasta"
OUT = "references/flucut_builtin_references/flu-b-references-v5-v1.fasta"


def main():
  keep, n = False, 0
  with open(SOURCE) as src, open(OUT, "w") as out:
    for line in src:
      if line.startswith(">"):
        keep = "Influenza B virus" in line
        n += keep
      if keep:
        out.write(line)
  print(f"{n} influenza B records written to {OUT}")


if __name__ == "__main__":
  main()
