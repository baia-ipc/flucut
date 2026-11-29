"""The subtype IRMA calls from the untrimmed reads of each sample: the
HA and NA subtypes in the names of its consensus files (A_HA_H5.fasta,
A_NA_N1.fasta); the HA subtype alone if there is no NA consensus, "-"
if there is neither.

Usage: irma_subtype.py > irma_subtype.tsv
Output: sample, subtype
"""

import glob
import os
import re
import sys

import site_lib


def subtype(irma_dir):
  names = [os.path.basename(f)
           for f in glob.glob(os.path.join(irma_dir, "*.fasta"))]
  found = []
  for gene, letter in (("HA", "H"), ("NA", "N")):
    calls = sorted({m.group(1) for n in names
                    for m in [re.match(rf"A_{gene}_({letter}\d+)\.fasta$",
                                       n)] if m})
    found.append("/".join(calls))
  return "".join(found) or "-"


def main():
  rows = [[s["sample"], subtype(s["irma_untrimmed_dir"])]
          for s in site_lib.dataset().samples]
  site_lib.write_tsv(sys.stdout, ["sample", "subtype"], rows)


if __name__ == "__main__":
  main()
