"""Edit distance of the IRMA consensus of the untrimmed reads and of the
reads of some arms (setting record_arms) from the closest record of the
isolate, by segment.

Usage: python3 consensus_vs_record.py > results/consensus_vs_record.tsv
"""

import glob
import os

import edlib

import trimmed_runs as tr
from Bio import SeqIO
from studylib.sequences import first_sequence


def main():
  arms = [tr.UNTRIMMED] + list(tr.setting("record_arms"))
  print("\t".join(["run", "segment", "record", "length_record"]
                  + [f"edits_{a}" for a in arms]))
  for run in tr.runs():
    d = tr.run_dir(run)
    isolate = [(r.id, str(r.seq).upper())
               for r in SeqIO.parse(tr.isolate_fasta(run), "fasta")]
    for f in sorted(glob.glob(f"{d}/irma_{tr.UNTRIMMED}/A_*.fasta")):
      seg = os.path.basename(f)[2:-6]
      cons = {a: first_sequence(f"{d}/irma_{a}/A_{seg}.fasta")
              for a in arms}
      acc, rec = min(isolate, key=lambda r: edlib.align(
          cons[tr.UNTRIMMED], r[1])["editDistance"])
      e = [edlib.align(cons[a], rec)["editDistance"] for a in arms]
      print("\t".join(map(str, [run, seg, acc, len(rec)] + e)))


if __name__ == "__main__":
  main()
