# (c) 2026 Giorgio Gonnella
"""How well do the reads of a segment fit each candidate subtype?

The reads whose best match in the panel is the HA or the NA (table of
best_match.py) are aligned again to the references of one subtype at a
time, so that a subtype is measured on its own and not only against the
competition. Per subtype: the reads that align at all, their median
identity and the median share of the read aligned, and the breadth of
the best record of the subtype that the reads cover at least ten times
deep.

Usage:
  subtype_support.py <best.tsv> <reads.fastq.gz> <gene> <paneldir> \\
      <workdir> <out.tsv> [<subtypes>] [<threads>]

<gene> is HA or NA; <subtypes> a comma-separated list (default: every
subtype of that gene in <paneldir>); <paneldir> holds <subtype>.fasta
and records.tsv (split_panel.py).

Output columns: gene, subtype, reads_in, reads_aligned, aligned_share,
identity_median, read_share_median, best_record, record_length,
covered_10x.
"""

import csv
import os
import statistics
import subprocess
import sys

from Bio import SeqIO
from Bio import SeqIO
from Bio.Seq import Seq
from Bio.SeqRecord import SeqRecord
from studylib.sequences import fastq_pairs, read_name

MIN_DEPTH = 10


def read_names(best, gene):
  with open(best) as f:
    return {r["read"] for r in csv.DictReader(f, delimiter="\t")
            if r["gene"] == gene}


def write_reads(fastq, names, out):
  """The records of <fastq> whose name is in <names>, as FASTA."""
  kept = 0
  with open(out, "w") as o:
    for title, seq in fastq_pairs(fastq):
      name = read_name(title)
      if name in names:
        SeqIO.write(SeqRecord(Seq(seq), id=name, description=""), o,
                    "fasta-2line")
        kept += 1
  return kept


def align(reference, reads, paf, threads):
  if not os.path.exists(paf):
    with open(paf + ".part", "w") as out:
      subprocess.run(["minimap2", "-x", "map-ont", "-c", "--secondary=no",
                      "-t", str(threads), reference, reads],
                     stdout=out, stderr=subprocess.DEVNULL, check=True)
    os.rename(paf + ".part", paf)
  return paf


def best_per_read(paf):
  """read -> (reference, identity, read_share, start, end, ref_length)."""
  kept = {}
  with open(paf) as f:
    for line in f:
      c = line.rstrip("\n").split("\t")
      score = int(next((t[5:] for t in c[12:] if t.startswith("AS:i:")),
                       0))
      name = c[0]
      if name in kept and kept[name][0] >= score:
        continue
      identity = int(c[9]) / max(1, int(c[10]))
      share = (int(c[3]) - int(c[2])) / max(1, int(c[1]))
      kept[name] = (score, (c[5].split()[0], identity, share,
                            int(c[7]), int(c[8]), int(c[6])))
  return {name: value for name, (score, value) in kept.items()}


def covered(matches, reference):
  """The share of <reference> covered at least MIN_DEPTH times."""
  rows = [m for m in matches.values() if m[0] == reference]
  if not rows:
    return 0.0, 0
  length = rows[0][5]
  depth = [0] * (length + 1)
  for _, _, _, start, end, _ in rows:
    depth[start] += 1
    depth[end] -= 1
  running, deep = 0, 0
  for position in range(length):
    running += depth[position]
    deep += running >= MIN_DEPTH
  return deep / length, length


def main(best, fastq, gene, paneldir, workdir, out, subtypes, threads):
  os.makedirs(workdir, exist_ok=True)
  names = read_names(best, gene)
  reads = os.path.join(workdir, "%s.fasta" % gene)
  total = write_reads(fastq, names, reads)
  letter = gene[0] if gene == "HA" else "N"
  if not subtypes:
    subtypes = sorted((f[:-6] for f in os.listdir(paneldir)
                       if f.endswith(".fasta") and f[0] == letter),
                      key=lambda s: int(s[1:]))
  with open(out, "w") as f:
    f.write("gene\tsubtype\treads_in\treads_aligned\taligned_share"
            "\tidentity_median\tread_share_median\tbest_record"
            "\trecord_length\tcovered_10x\n")
    for subtype in subtypes:
      paf = align(os.path.join(paneldir, subtype + ".fasta"), reads,
                  os.path.join(workdir, "%s.paf" % subtype), threads)
      matches = best_per_read(paf)
      if matches:
        counts = {}
        for reference, *_ in matches.values():
          counts[reference] = counts.get(reference, 0) + 1
        top = max(counts, key=counts.get)
        breadth, length = covered(matches, top)
        identity = statistics.median(m[1] for m in matches.values())
        share = statistics.median(m[2] for m in matches.values())
      else:
        top, breadth, length, identity, share = "", 0.0, 0, 0.0, 0.0
      f.write("%s\t%s\t%d\t%d\t%.4f\t%.4f\t%.4f\t%s\t%d\t%.4f\n" % (
          gene, subtype, total, len(matches),
          len(matches) / max(1, total), identity, share, top, length,
          breadth))


if __name__ == "__main__":
  if len(sys.argv) not in (7, 8, 9):
    sys.exit(__doc__)
  main(sys.argv[1], sys.argv[2], sys.argv[3], sys.argv[4], sys.argv[5],
       sys.argv[6],
       sys.argv[7].split(",") if len(sys.argv) > 7 and sys.argv[7] else [],
       sys.argv[8] if len(sys.argv) > 8 else 8)
