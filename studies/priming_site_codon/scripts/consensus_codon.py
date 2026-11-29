"""The codon at the priming site in the IRMA consensus of each sample,
assembled from the untrimmed reads (irma_untrimmed_dir) and from the
reads flucut wrote (irma_dir).

The codon is found by the protein motif around the site's residue,
taken from the reference, in the three frames of the consensus of the
site's segment. Where the primer's bases have replaced more than the
codon, the frame can shift at the site and the motif is not found: the
codon is then located by the template just downstream, which the primer
does not reach. `found_by` says which of the two found it.

Usage: consensus_codon.py > consensus_codon.tsv
Output: sample, assembly, record, residue, codon, window, found_by
"""

import glob
import os
import re
import sys

import site_lib
from Bio import SeqIO

COLUMNS = ["sample", "assembly", "record", "residue", "codon", "window",
           "found_by"]
ASSEMBLIES = {"untrimmed": "irma_untrimmed_dir", "trimmed": "irma_dir"}


def segment_files(irma_dir, segment):
  """the consensus files of <segment> in an IRMA output (A_HA_H5.fasta
  and the like; those of amended_consensus/ are numbered in the order of
  assembly, not by segment, and are not read)"""
  name = re.compile(r"(^|_)" + re.escape(segment) + r"(_|\.)")
  return [f for f in sorted(glob.glob(os.path.join(irma_dir, "*.fasta")))
          if name.search(os.path.basename(f))]


def find_codon(site, irma_dir):
  """[record, residue, codon, window, found_by]; the record says why
  where no codon is found"""
  if not os.path.isdir(irma_dir):
    return ["no assembly", "-", "-", "-", "-"]
  files = segment_files(irma_dir, site.segment)
  for f in files:
    for record in SeqIO.parse(f, "fasta"):
      name, seq = record.id, str(record.seq).upper().replace("-", "")
      hit = site.by_motif(seq)
      if hit:
        return [name, *hit, "protein motif"]
      hit = site.by_anchor(seq)
      if hit:
        return [name, *hit, "downstream template"]
  if not files:
    return [f"no {site.segment} consensus", "-", "-", "-", "-"]
  return ["site not found", "-", "-", "-", "-"]


def main():
  site = site_lib.priming_site()
  rows = []
  for s in site_lib.dataset().samples:
    for assembly, column in ASSEMBLIES.items():
      rows.append([s["sample"], assembly, *find_codon(site, s[column])])
  site_lib.write_tsv(sys.stdout, COLUMNS, rows)


if __name__ == "__main__":
  main()
