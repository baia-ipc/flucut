"""A genome of influenza A read from a sequencing run, segments end to end.

GenBank records of recent viruses rarely carry the untranslated regions
up to the conserved termini, which the simulation needs. A genome can be
read from a sequencing run instead (genome-from-run.sh): its reads
trimmed by cutadapt
(every primer base removed) are assembled by IRMA with the reference
elongation, which extends the consensus into the untranslated regions;
the majority consensus of each segment then lacks only the bases of the
primers, the conserved termini, which are added: Uni12 (AGCGAAAGCAGG in
segments 1-3, AGCAAAAGCAGG in 4-8) and the Uni13 site (CCTTGTTTCTACT).

As a check, the same run trimmed by flucut with its defaults (which
keeps the termini at the terminal ends) is assembled the same way: the
two consensus sequences must agree between the termini.

Usage: read-simulation genome-from-run <name> <IRMA dir, cutadapt>
    <IRMA dir, flucut> <out.fasta> <check.tsv>
Writes the genome (headers "<name>_<gene> segment <n>", as simulate.py
needs) and the check table: segment, length, the bases of the flucut
consensus before and after the cutadapt one (12 and 13 when they
agree), and the differences between them in the shared part.
"""

import glob
import os
import sys

import edlib

GENES = ["PB2", "PB1", "PA", "HA", "NP", "NA", "MP", "NS"]
UNI13_SITE = "CCTTGTTTCTACT"


def uni12(n):
  return "AGCGAAAGCAGG" if n <= 3 else "AGCAAAAGCAGG"


def consensus(irma, gene):
  files = sorted(glob.glob(os.path.join(irma, "A_%s*.fasta" % gene)))
  if len(files) != 1:
    sys.exit("%s: %d consensus files of %s" % (irma, len(files), gene))
  with open(files[0]) as f:
    return "".join(l.strip() for l in f if not l.startswith(">")).upper()


def main(argv=None):
  argv = argv if argv is None else argv
  if len(argv) != 5:
    sys.exit(__doc__)
  name, cut_dir, flucut_dir, out, check = argv
  with open(out, "w") as fasta, open(check, "w") as table:
    table.write("segment\tgene\tlength\tflucut_before\tflucut_after\t"
                "differences\tambiguous\n")
    for n, gene in enumerate(GENES, 1):
      core = consensus(cut_dir, gene)
      other = consensus(flucut_dir, gene)
      res = edlib.align(core, other, mode="HW", task="locations")
      start, end = res["locations"][0]
      seq = uni12(n) + core + UNI13_SITE
      ambiguous = sum(b not in "ACGT" for b in seq)
      table.write("%d\t%s\t%d\t%d\t%d\t%d\t%d\n" % (
          n, gene, len(seq), start, len(other) - 1 - end,
          res["editDistance"], ambiguous))
      fasta.write(">%s_%s segment %d\n%s\n" % (name, gene, n, seq))


if __name__ == "__main__":
  main()
