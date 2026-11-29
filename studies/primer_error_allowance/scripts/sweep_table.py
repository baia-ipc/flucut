"""What flucut finds on Illumina reads with each value of the errors
allowed in a primer (the step sweep of run.sh).

For each sample and value: the reads, the share of the reads with a
primer found at their start (left or right primer: on Illumina reads a
primer is searched at the read start only), the share written as
internally primed, the bases removed, and the reads which start at a
conserved segment terminus with the primer found. A read starts at a
terminus when its first bases hold one of the termini exactly (influenza
A: AGCAAAAGCAGG, AGCGAAAGCAGG, AGTAGAAACAAGG; influenza B: AGCAGAAGC,
AGTAGAAACA, AGTAGTAACA) after at most OFFSET other bases (what is left
of the primer tail); such a read carries a primer, and is the one the
search must not miss. The chance matches cannot be told apart read by
read, but their number is bounded: at most the reads with a primer found
minus the terminus reads with a primer found.

Usage: python sweep_table.py <sweep dir> <value>...
Input: <sweep dir>/<sample>/reads.fastq.gz, <sweep dir>/<sample>/e<value>/
Output (stdout): one row per sample (column run) and value.
"""
import json
import os
import re
import sys

from predictions_eval.flucut_names import CT_INTERNAL_5P, present_name
from studylib.sequences import fastq_pairs, read_name

OFFSET = 12
TERMINI = re.compile(r"^.{0,%d}(AGC[AG]AAAGCAGG|AGTAGAAACAAGG|AGCAGAAGC|"
          r"AGTAG[AT]AACA)" % OFFSET)


def main(sweep_dir, values):
  print("run\terrors_allowed\treads\tprimer_found\tprimer_found_share\t"
     "written_internal_share\tbases_removed_share\tterminus_reads\t"
     "terminus_reads_primer_found\tterminus_reads_primer_found_share\t"
     "other_primer_found_share")
  for run in sorted(os.listdir(sweep_dir)):
    d = os.path.join(sweep_dir, run)
    terminus = set()
    for title, seq in fastq_pairs(os.path.join(d, "reads.fastq.gz")):
      if TERMINI.match(seq):
        terminus.add(read_name(title))
    for v in values:
      out = os.path.join(d, "e" + v)
      s = json.load(open(os.path.join(out, "flucut_summary.json")))
      g = s["groups"][0]
      written = {present_name(k): v
                 for k, v in g["written_by_category"].items()}
      n = g["reads"]["in"]
      found = found_terminus = 0
      for title, _ in fastq_pairs(os.path.join(out, "reads.fastq.gz")):
        tags = title.split("\t")
        name = read_name(tags[0])
        if re.search(r"_j\d+$", name):
          continue
        if any(t.startswith(("fl:Z:", "fr:Z:")) for t in tags):
          found += 1
          if name in terminus:
            found_terminus += 1
      r = g["reads"]
      print("%s\t%s\t%d\t%d\t%.4f\t%.4f\t%.4f\t%d\t%d\t%s\t%.4f" % (
        run, v, n, found, found / n,
        written[CT_INTERNAL_5P] / n,
        1 - r["bases_written"] / r["bases_in"], len(terminus),
        found_terminus,
        "%.4f" % (found_terminus / len(terminus)) if terminus
        else "NA", (found - found_terminus) / n))


if __name__ == "__main__":
  if len(sys.argv) < 3:
    sys.exit(__doc__)
  main(sys.argv[1], sys.argv[2:])
