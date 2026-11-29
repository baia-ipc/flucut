"""Residues that differ between the consensus of the untrimmed reads and
that of the trimmed reads, by segment.

The consensus of each arm (IRMA majority consensus) is translated from
its first base, the coding sequences of the isolate's records being whole
codons from the initiator methionine, and compared with the translation of
the untrimmed consensus residue by residue (segments whose untrimmed
consensus does not start at an ATG, or has a length which is not a
multiple of 3, are skipped). One row per residue and run;
tools_differing counts the arms whose residue differs from the untrimmed
one, and aa_trimmed is that of the arm of the setting trimmed_arm.

Usage: python3 protein_differences.py > results/protein_differences.tsv
"""

import glob
import os

import trimmed_runs as tr


def protein(seq):
  return "".join(tr.translate(seq[i:i + 3])
                 for i in range(0, len(seq) - 2, 3))


def main():
  print("\t".join(["run", "segment", "residue", "aa_untrimmed", "aa_trimmed",
                   "tools_differing", "tools_total"]))
  trimmed = tr.setting("trimmed_arm")
  for run in tr.runs():
    d = tr.run_dir(run)
    for f in sorted(glob.glob(f"{d}/irma_{tr.UNTRIMMED}/A_*.fasta")):
      seg = os.path.basename(f)[2:-6]
      untr = tr.read_fasta(f)[0][1]
      if len(untr) % 3 or not untr.startswith("ATG"):
        continue
      base = protein(untr)
      per_tool = {}
      for t in tr.arms():
        g = f"{d}/irma_{t}/A_{seg}.fasta"
        if os.path.exists(g):
          per_tool[t] = protein(tr.read_fasta(g)[0][1])
      for i, a in enumerate(base):
        diff = [t for t, p in per_tool.items()
                if len(p) != len(base) or p[i] != a]
        if diff:
          print("\t".join(map(str, [run, seg, i + 1, a,
                                    per_tool[trimmed][i], len(diff),
                                    len(per_tool)])))


if __name__ == "__main__":
  main()
